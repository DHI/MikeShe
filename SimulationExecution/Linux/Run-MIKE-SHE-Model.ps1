<#
Uploads a local MIKE SHE .she model to an already set-up VM (see
SetupMachine\Setup-MIKE-SHE-Linux-Vm.ps1), runs MSHE_PreProcessor then MSHE_WaterMovement on it
(printing both logs), then downloads back every file the run produced -- result/output files and
logs, anything newer than the upload -- and extracts them alongside the original model files in
the same local folder.

The model's whole containing folder is uploaded (timestamps preserved, since the PreProcessor
rejects a model that looks "modified after load" otherwise) to ~/models/<folder name> on the VM.
Only the files the run actually created or touched come back down (identified via an mtime
marker written right after the upload completes), not a re-copy of the whole folder.

Put the SSH private key (.pem) for the VM in this same folder -- it is picked up automatically,
being the only .pem file here.

Settings are read from run-config.txt (in this same folder) instead of interactive prompts --
fill that file in and run the script with no arguments:
  .\Run-MIKE-SHE-Model.ps1
A command-line parameter, when given, overrides that file's value for this run only, e.g.:
  .\Run-MIKE-SHE-Model.ps1 -VmPublicIp "20.1.2.3" -ModelShePath "C:\path\to\Model.she"
#>

param(
    [string]$VmPublicIp,
    [string]$ModelShePath,

    [string]$ConfigPath   # defaults to run-config.txt next to this script
)

# Fixed, not exposed as parameters -- this script only takes a VM IP and a model path. Matches
# Setup-MIKE-SHE-Linux-Vm.ps1's default admin username and its same auto-detected .pem key.
$AdminUsername = "azureuser"

# MSHE_WaterMovement is not killed-and-retried on a timeout like other steps (unlike a harmless
# mkdir, killing the local ssh client while a simulation is still genuinely running would SIGHUP
# and abort it on the VM). Raise this if a model is expected to run longer than an hour.
$ModelRunTimeoutSeconds = 3600

$ErrorActionPreference = "Stop"
$ScriptDir = if ($PSScriptRoot) { $PSScriptRoot } else { Get-Location }
# This script is fully self-contained -- no dependency on a shared helper file or folder.
# The .pem key and the functions below are all local to this RunModel folder; the functions are
# duplicated in SetupMachine\Setup-MIKE-SHE-Linux-Vm.ps1 rather than shared, intentionally.

# Reads a simple "key=value" text config file into a hashtable. Blank lines and lines starting
# with # are skipped. A missing file returns an empty hashtable rather than throwing, so the
# script can still fall back to its own parameter defaults when no config file exists yet. A
# value wrapped in matching quotes (e.g. pasted via Windows Explorer's "Copy as path", which
# wraps the whole path in double quotes) has them stripped, since a literal quote character is
# never actually part of a Windows path and would otherwise make Get-Item/Test-Path fail to find
# a file that really does exist.
function Read-ConfigFile {
    param([Parameter(Mandatory)][string]$Path)
    $config = @{}
    if (-not (Test-Path $Path)) { return $config }
    foreach ($line in Get-Content -Path $Path) {
        $trimmed = $line.Trim()
        if (-not $trimmed -or $trimmed.StartsWith('#')) { continue }
        $idx = $trimmed.IndexOf('=')
        if ($idx -lt 0) { continue }
        $key = $trimmed.Substring(0, $idx).Trim()
        $value = $trimmed.Substring($idx + 1).Trim()
        if (($value.StartsWith('"') -and $value.EndsWith('"')) -or
            ($value.StartsWith("'") -and $value.EndsWith("'"))) {
            if ($value.Length -ge 2) { $value = $value.Substring(1, $value.Length - 2) }
        }
        if ($key) { $config[$key] = $value }
    }
    return $config
}

function Get-AutoDetectedPemPath {
    param([Parameter(Mandatory)][string]$ScriptDir)
    $pemFiles = @(Get-ChildItem -Path $ScriptDir -Filter "*.pem")
    if ($pemFiles.Count -eq 1) { return $pemFiles[0].FullName }
    if ($pemFiles.Count -gt 1) {
        throw "Multiple .pem files found in $ScriptDir ($($pemFiles.Name -join ', ')). Pass the right one via -SshPrivateKeyPath."
    }
    return $null
}

function Set-PemKeyPermissions {
    param([Parameter(Mandatory)][string]$SshPrivateKeyPath)
    Write-Host "Restricting permissions on $SshPrivateKeyPath (OpenSSH refuses a key that's readable by others)..."
    $out1 = icacls $SshPrivateKeyPath /inheritance:r 2>&1
    if ($LASTEXITCODE -ne 0) {
        throw "icacls failed to strip inherited permissions on '$SshPrivateKeyPath' (exit $LASTEXITCODE): $out1`n" +
              "This usually means you're not the file's owner and your current (non-elevated) session " +
              "lacks rights to change its permissions. Fix it from an elevated PowerShell (Run as Administrator):`n" +
              "  takeown /F `"$SshPrivateKeyPath`"`n" +
              "  icacls `"$SshPrivateKeyPath`" /inheritance:r`n" +
              "  icacls `"$SshPrivateKeyPath`" /grant:r `"`$env:USERNAME`:(R)`""
    }
    $out2 = icacls $SshPrivateKeyPath /grant:r "${env:USERNAME}:(R)" 2>&1
    if ($LASTEXITCODE -ne 0) {
        throw "icacls failed to grant your user read-only access on '$SshPrivateKeyPath' (exit $LASTEXITCODE): $out2`n" +
              "This usually means you're not the file's owner and your current (non-elevated) session " +
              "lacks rights to change its permissions. Fix it from an elevated PowerShell (Run as Administrator):`n" +
              "  takeown /F `"$SshPrivateKeyPath`"`n" +
              "  icacls `"$SshPrivateKeyPath`" /inheritance:r`n" +
              "  icacls `"$SshPrivateKeyPath`" /grant:r `"`$env:USERNAME`:(R)`""
    }
}

function New-SshOpts {
    param([Parameter(Mandatory)][string]$SshPrivateKeyPath)
    return @("-i", $SshPrivateKeyPath, "-o", "StrictHostKeyChecking=no", "-o", "ConnectTimeout=5",
             "-o", "ServerAliveInterval=5", "-o", "ServerAliveCountMax=3")
}

# Builds a single Windows command-line string from an argument array using the same quoting
# rules the C runtime / CommandLineToArgvW expects, so ssh/scp receive each element as one
# argument. Needed because ProcessStartInfo.ArgumentList returns $null on this machine's .NET
# instead of an auto-initialized collection, so it cannot be used to add arguments safely.
function ConvertTo-ArgumentString {
    param([string[]]$Arguments)
    $parts = foreach ($arg in $Arguments) {
        if ($arg -eq '') {
            '""'
        } elseif ($arg -notmatch '[\s"]') {
            $arg
        } else {
            $sb = [System.Text.StringBuilder]::new()
            [void]$sb.Append('"')
            $i = 0
            while ($i -lt $arg.Length) {
                $backslashes = 0
                while ($i -lt $arg.Length -and $arg[$i] -eq '\') { $backslashes++; $i++ }
                if ($i -eq $arg.Length) {
                    [void]$sb.Append('\' * ($backslashes * 2))
                    break
                } elseif ($arg[$i] -eq '"') {
                    [void]$sb.Append('\' * ($backslashes * 2 + 1))
                    [void]$sb.Append('"')
                    $i++
                } else {
                    [void]$sb.Append('\' * $backslashes)
                    [void]$sb.Append($arg[$i])
                    $i++
                }
            }
            [void]$sb.Append('"')
            $sb.ToString()
        }
    }
    return ($parts -join ' ')
}

# Some freshly-booted Ubuntu images run a backgrounded MOTD/update-check script on every SSH
# session that inherits the session's stdout/stderr; that background process can keep the SSH
# channel open (and ssh.exe hanging) even after the actual remote command has already finished.
# Invoke-Native kills the client after $TimeoutSeconds so the script can never hang forever on
# this -- but that means a timeout here does NOT always mean the remote command failed; it may
# have already succeeded on the VM. If a step times out, it's worth checking the VM directly
# before assuming it needs to be redone (idempotent steps are safe to simply re-run).
function Invoke-Native {
    param(
        [Parameter(Mandatory)][string]$Exe,
        [Parameter(Mandatory)][string[]]$ArgList,
        [int]$TimeoutSeconds = 120
    )
    $psi = New-Object System.Diagnostics.ProcessStartInfo
    $psi.FileName = $Exe
    $psi.Arguments = ConvertTo-ArgumentString -Arguments $ArgList
    $psi.RedirectStandardOutput = $true
    $psi.RedirectStandardError = $true
    $psi.UseShellExecute = $false

    $proc = [System.Diagnostics.Process]::Start($psi)
    $stdoutTask = $proc.StandardOutput.ReadToEndAsync()
    $stderrTask = $proc.StandardError.ReadToEndAsync()
    $exited = $proc.WaitForExit($TimeoutSeconds * 1000)

    if (-not $exited) {
        Write-Host "  -- '$Exe' gave no response within ${TimeoutSeconds}s -- killing it --" -ForegroundColor Yellow
        try { $proc.Kill() } catch {}
        $proc.WaitForExit(5000) | Out-Null
        try { if ($stdoutTask.Result) { Write-Host $stdoutTask.Result } } catch {}
        try { if ($stderrTask.Result) { Write-Host $stderrTask.Result } } catch {}
        return 124
    }

    try { if ($stdoutTask.Result) { Write-Host $stdoutTask.Result } } catch {}
    try { if ($stderrTask.Result) { Write-Host $stderrTask.Result } } catch {}
    return $proc.ExitCode
}

# The MOTD/session hang above seems to be intermittent, not permanent -- a fresh attempt after a
# timeout often succeeds in a few seconds. So retry every step on a 124 (our own timeout sentinel)
# a couple of times before giving up; a real remote-side failure (non-124, non-zero) is returned
# immediately without retrying.
function Invoke-NativeWithRetry {
    param(
        [Parameter(Mandatory)][string]$Exe,
        [Parameter(Mandatory)][string[]]$ArgList,
        [int]$TimeoutSeconds = 120,
        [int]$MaxAttempts = 3
    )
    for ($attempt = 1; $attempt -le $MaxAttempts; $attempt++) {
        $exitCode = Invoke-Native -Exe $Exe -ArgList $ArgList -TimeoutSeconds $TimeoutSeconds
        if ($exitCode -ne 124) { return $exitCode }
        if ($attempt -lt $MaxAttempts) {
            Write-Host "  (retrying, attempt $($attempt + 1) of $MaxAttempts)" -ForegroundColor Yellow
        }
    }
    return 124
}

function Wait-SshConnected {
    param(
        [Parameter(Mandatory)][string[]]$SshOpts,
        [Parameter(Mandatory)][string]$Target,
        [int]$TimeoutMinutes = 2,
        [int]$PerAttemptTimeoutSeconds = 20
    )
    Write-Host "Connecting to $Target ..."
    $deadline = (Get-Date).AddMinutes($TimeoutMinutes)
    do {
        $exitCode = Invoke-Native -Exe "ssh" -ArgList ($SshOpts + @($Target, "echo ok")) -TimeoutSeconds $PerAttemptTimeoutSeconds
        $connected = ($exitCode -eq 0)
        if (-not $connected) { Start-Sleep -Seconds 5 }
    } while (-not $connected -and (Get-Date) -lt $deadline)
    if (-not $connected) { throw "Could not SSH to $Target. Check the IP, that the VM is running, and that your public key is in its authorized_keys." }
    Write-Host "Connected."
}

$SshPrivateKeyPath = Get-AutoDetectedPemPath -ScriptDir $ScriptDir

if (-not $PSBoundParameters.ContainsKey('ConfigPath')) { $ConfigPath = Join-Path $ScriptDir "run-config.txt" }
$config = Read-ConfigFile -Path $ConfigPath

# A value already given on the command line wins; otherwise fall back to the config file.
if (-not $PSBoundParameters.ContainsKey('VmPublicIp') -and $config.VmPublicIp)     { $VmPublicIp = $config.VmPublicIp }
if (-not $PSBoundParameters.ContainsKey('ModelShePath') -and $config.ModelShePath) { $ModelShePath = $config.ModelShePath }

Write-Host "=== MIKE SHE for Linux - upload and run a model ===" -ForegroundColor Cyan
Write-Host "Settings read from $ConfigPath (command-line parameters override it)." -ForegroundColor Cyan
Write-Host ""

if (-not $VmPublicIp) {
    throw "No VM public IP given. Set VmPublicIp in $ConfigPath, or pass it via -VmPublicIp."
}
if (-not $SshPrivateKeyPath) {
    throw "No .pem file found in $ScriptDir. Put the SSH private key from the VM's setup there."
}
if (-not (Test-Path $SshPrivateKeyPath)) {
    throw "SSH private key not found at $SshPrivateKeyPath."
}
if (-not $ModelShePath) {
    throw "No model path given. Set ModelShePath in $ConfigPath, or pass it via -ModelShePath."
}
$modelFile = Get-Item -Path $ModelShePath -ErrorAction SilentlyContinue
if (-not $modelFile) { throw "Model file not found at $ModelShePath." }
$modelLocalDir = $modelFile.DirectoryName
$modelFolderName = Split-Path -Leaf $modelLocalDir
$modelFileName = $modelFile.Name
$modelShellBase = $modelFile.BaseName

Set-PemKeyPermissions -SshPrivateKeyPath $SshPrivateKeyPath

# Native commands (ssh/scp) write routine, harmless messages to stderr (e.g. "added host key").
# Under $ErrorActionPreference = "Stop" those get turned into terminating errors, so switch to
# "Continue" from here on; Invoke-Native/-WithRetry check exit codes explicitly instead of relying
# on PowerShell's automatic error conversion.
$ErrorActionPreference = "Continue"

$sshOpts = New-SshOpts -SshPrivateKeyPath $SshPrivateKeyPath
$target = "$AdminUsername@$VmPublicIp"

Wait-SshConnected -SshOpts $sshOpts -Target $target

Write-Host "Uploading model '$modelFileName' (from $modelLocalDir)..."
$exitCode = Invoke-NativeWithRetry -Exe "ssh" -ArgList ($sshOpts + @($target, "mkdir -p ~/models")) -TimeoutSeconds 30
if ($exitCode -ne 0) { throw "Creating ~/models on the VM failed (exit code $exitCode)." }
# A previous run's PreProcessor/WaterMovement can leave files, or even the whole directory,
# read-only (to prevent accidental modification) -- a plain re-upload or rm -rf can't touch
# that: "Permission denied" even though you own it, since deleting an entry needs write
# permission on its containing directory too. chmod it back to writable first (ignoring
# failure -- there's nothing to chmod on a first run, when the directory doesn't exist yet),
# then wipe it, so every run starts from a clean slate.
$chmodAndRemoveCmd = "chmod -R u+w ~/models/`"$modelFolderName`" 2>/dev/null; rm -rf ~/models/`"$modelFolderName`""
$exitCode = Invoke-NativeWithRetry -Exe "ssh" -ArgList ($sshOpts + @($target, $chmodAndRemoveCmd)) -TimeoutSeconds 30
if ($exitCode -ne 0) { throw "Removing the previous copy of the model directory on the VM failed (exit code $exitCode)." }
# -p preserves timestamps -- the PreProcessor rejects a model whose ECO Lab template looks
# "modified after load" if a plain copy touched its mtime. It also preserves file *mode*,
# though, and a Windows source folder (especially under OneDrive) commonly carries a
# "read-only" attribute that scp -p can translate into a remote mode with no write bit --
# so explicitly restore write permission right after, rather than trusting whatever came over.
$exitCode = Invoke-NativeWithRetry -Exe "scp" -ArgList ($sshOpts + @("-r", "-p", $modelLocalDir, "${target}:~/models/")) -TimeoutSeconds 600
if ($exitCode -ne 0) { throw "Uploading the model to the VM failed (exit code $exitCode)." }
$exitCode = Invoke-NativeWithRetry -Exe "ssh" -ArgList ($sshOpts + @($target, "chmod -R u+w ~/models/`"$modelFolderName`"")) -TimeoutSeconds 30
if ($exitCode -ne 0) { throw "Restoring write permissions on the uploaded model directory failed (exit code $exitCode)." }
Write-Host "Upload complete."

# Marks the moment the upload finished, so files the run produces can be told apart from the
# uploaded inputs afterward: anything with a newer mtime than this file was written by
# PreProcessor/WaterMovement, not uploaded.
$exitCode = Invoke-NativeWithRetry -Exe "ssh" -ArgList ($sshOpts + @($target, "touch ~/models/`"$modelFolderName`"/.mshe_upload_marker")) -TimeoutSeconds 30
if ($exitCode -ne 0) { throw "Creating the upload marker on the VM failed (exit code $exitCode)." }

# MSHE_PreProcessor/MSHE_WaterMovement write their real diagnostics to these log files, not
# stdout/stderr (which Invoke-Native already prints and is often empty on failure) -- so pull
# them before throwing, not just at the very end, or a failure here leaves nothing to debug from.
function Show-RemoteLogs {
    $logCmd = "tail -n 40 ~/models/`"$modelFolderName`"/`"$modelShellBase`"_PP.log ~/models/`"$modelFolderName`"/`"$modelShellBase`"_WM.log 2>&1"
    Invoke-NativeWithRetry -Exe "ssh" -ArgList ($sshOpts + @($target, $logCmd)) -TimeoutSeconds 30 | Out-Null
}

# Packages and downloads whatever new files exist (anything newer than .mshe_upload_marker) --
# called on success *and* on failure, since the log files that explain a failure are themselves
# "new files produced by the run" and are otherwise left stranded on the VM.
function Receive-NewResultFiles {
    Write-Host "Packaging new files produced by the run..."
    # Sanitized so the archive name itself never needs quoting in the ssh/scp commands below,
    # regardless of what characters the model folder's own name contains.
    $archiveName = ($modelFolderName -replace '[^A-Za-z0-9._-]', '_') + "_results.tar.gz"
    $packCmd = "cd ~/models/`"$modelFolderName`" && rm -f ../$archiveName && " +
               "find . -type f -newer .mshe_upload_marker ! -name '.mshe_upload_marker' -print0 | xargs -0 -r tar -czf ../$archiveName"
    $exitCode = Invoke-NativeWithRetry -Exe "ssh" -ArgList ($sshOpts + @($target, $packCmd)) -TimeoutSeconds 300
    if ($exitCode -ne 0) { Write-Host "Packaging new result files on the VM failed (exit code $exitCode)." -ForegroundColor Yellow; return }

    # xargs -r skips running tar at all when there are no new files, so the archive simply won't
    # exist in that case -- check for it rather than treating "nothing to package" as an error.
    $exitCode = Invoke-NativeWithRetry -Exe "ssh" -ArgList ($sshOpts + @($target, "test -f ~/models/$archiveName")) -TimeoutSeconds 30
    if ($exitCode -ne 0) {
        Write-Host "No new files were produced by the run -- nothing to download." -ForegroundColor Yellow
        return
    }

    Write-Host "Downloading new files..."
    $localArchive = Join-Path $env:TEMP $archiveName
    $exitCode = Invoke-NativeWithRetry -Exe "scp" -ArgList ($sshOpts + @("${target}:~/models/$archiveName", $localArchive)) -TimeoutSeconds 600
    if ($exitCode -ne 0) { Write-Host "Downloading result files from the VM failed (exit code $exitCode)." -ForegroundColor Yellow; return }

    Write-Host "Extracting new files into $modelLocalDir ..."
    $exitCode = Invoke-Native -Exe "tar" -ArgList @("-xzf", $localArchive, "-C", $modelLocalDir) -TimeoutSeconds 120
    if ($exitCode -ne 0) { Write-Host "Extracting downloaded result files failed (exit code $exitCode)." -ForegroundColor Yellow; return }
    Remove-Item $localArchive -Force

    Invoke-NativeWithRetry -Exe "ssh" -ArgList ($sshOpts + @($target, "rm -f ~/models/$archiveName")) -TimeoutSeconds 30 | Out-Null
    Write-Host "Done -- new files from the run are now in $modelLocalDir"
}

Write-Host "Running MSHE_PreProcessor on $modelFileName..."
$ppCmd = "source ~/MIKE/2027/mikevars.sh && cd ~/models/`"$modelFolderName`" && MSHE_PreProcessor `"$modelFileName`""
$exitCode = Invoke-NativeWithRetry -Exe "ssh" -ArgList ($sshOpts + @($target, $ppCmd)) -TimeoutSeconds 300
if ($exitCode -ne 0) {
    Write-Host "MSHE_PreProcessor failed -- tailing its log and fetching it back..." -ForegroundColor Yellow
    Show-RemoteLogs
    Receive-NewResultFiles
    throw "MSHE_PreProcessor failed (exit code $exitCode). Check the log output above (also copied into $modelLocalDir)."
}

Write-Host "Running MSHE_WaterMovement on $modelFileName (up to $ModelRunTimeoutSeconds s)..."
# Single attempt, no retry-on-timeout: if the sim is still genuinely running when our local
# client would be killed, retrying would kill a real in-progress run instead of a hung client.
$wmCmd = "source ~/MIKE/2027/mikevars.sh && cd ~/models/`"$modelFolderName`" && MSHE_WaterMovement `"$modelFileName`""
$exitCode = Invoke-Native -Exe "ssh" -ArgList ($sshOpts + @($target, $wmCmd)) -TimeoutSeconds $ModelRunTimeoutSeconds
if ($exitCode -eq 124) {
    # Not fetched here: the run may still genuinely be writing to these files on the VM, so
    # downloading now could grab a partial/incomplete log or result set.
    Write-Host "MSHE_WaterMovement did not finish within $ModelRunTimeoutSeconds s. It may still be running on the VM (check Model_WM.log there)." -ForegroundColor Yellow
} elseif ($exitCode -ne 0) {
    Write-Host "MSHE_WaterMovement failed -- tailing its log and fetching it back..." -ForegroundColor Yellow
    Show-RemoteLogs
    Receive-NewResultFiles
    throw "MSHE_WaterMovement failed (exit code $exitCode). Check the log output above (also copied into $modelLocalDir)."
} else {
    Receive-NewResultFiles
}

Write-Host "Tailing logs..."
Show-RemoteLogs

