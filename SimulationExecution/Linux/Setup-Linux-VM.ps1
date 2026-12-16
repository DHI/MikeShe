<#
Connects to an Azure Linux VM you've already created (e.g. via the Azure Portal) and sets it up
for testing MIKE SHE for Linux: installs OS prerequisites, pushes the install packages to it over
scp, runs the install.sh steps, and optionally configures the internet licence.

This script does NOT create any Azure resources -- create the VM yourself first (Portal, or
however your organisation allows), with SSH key auth, and note its public IP address. Put the
.pem private key the Portal gave you in this same folder before running the script -- it is picked
up automatically, being the only .pem file there. The install packages (MIKE_Common_*.tgz,
MIKE_SHE_*.tgz, MIKE+_*.tgz) are likewise always taken from this script's own folder.

Licensing uses the internet licence (not network licence), since this VM has no VPN/ExpressRoute
back to DHI's network -- only the public internet is reachable. That needs the "Server" and "User"
identification strings DHI sends by e-mail (see
https://docs.mike-she.dhigroup.com/en/2027/News/linux/#internet-licence).

Once this has completed, use RunModel\Run-MIKE-SHE-Model.ps1 to upload and run an actual .she model.

Settings are read from Setup-Linux-VM.config (in this same folder) instead of interactive prompts --
fill that file in and run the script with no arguments:
  .\Setup-Linux-VM.ps1
A command-line parameter, when given, overrides that file's value for this run only, e.g.:
  .\Setup-Linux-VM.ps1 -VmPublicIp "20.1.2.3" -LicenseServerId "<Server id>" -LicenseUserId "<User id>"
#>

param(
    [string]$VmPublicIp,
    [string]$AdminUsername = "azureuser",
    [string]$LicenseServerId,  # "Server" identification string from DHI's internet-licence e-mail, optional
    [string]$LicenseUserId,    # "User" identification string from DHI's internet-licence e-mail, optional

    [string]$ConfigPath        # defaults to Setup-Linux-VM.config next to this script
)

$ErrorActionPreference = "Stop"
$ScriptDir = if ($PSScriptRoot) { $PSScriptRoot } else { Get-Location }
# This script is fully self-contained -- no dependency on a shared helper file or folder.
# The .pem key, install packages and functions below are all local to this SetupMachine folder;
# the functions are duplicated in RunModel\Run-MIKE-SHE-Model.ps1 rather than shared, intentionally.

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
    icacls $SshPrivateKeyPath /inheritance:r | Out-Null
    icacls $SshPrivateKeyPath /grant:r "${env:USERNAME}:(R)" | Out-Null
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

# Always this script's own folder -- neither is meant to vary between runs, so they're not
# config-file or command-line settings.
$PackagePath = $ScriptDir
$SshPrivateKeyPath = Get-AutoDetectedPemPath -ScriptDir $ScriptDir

if (-not $PSBoundParameters.ContainsKey('ConfigPath')) { $ConfigPath = Join-Path $ScriptDir "Setup-Linux-VM.config" }
$config = Read-ConfigFile -Path $ConfigPath

# A value already given on the command line wins; otherwise fall back to the config file.
if (-not $PSBoundParameters.ContainsKey('VmPublicIp') -and $config.VmPublicIp)             { $VmPublicIp = $config.VmPublicIp }
if (-not $PSBoundParameters.ContainsKey('AdminUsername') -and $config.AdminUsername)       { $AdminUsername = $config.AdminUsername }
if (-not $PSBoundParameters.ContainsKey('LicenseServerId') -and $config.LicenseServerId)   { $LicenseServerId = $config.LicenseServerId }
if (-not $PSBoundParameters.ContainsKey('LicenseUserId') -and $config.LicenseUserId)       { $LicenseUserId = $config.LicenseUserId }

Write-Host "=== MIKE SHE for Linux - set up an existing Azure VM ===" -ForegroundColor Cyan
Write-Host "Settings read from $ConfigPath (command-line parameters override it)." -ForegroundColor Cyan
Write-Host ""

if (-not $VmPublicIp) {
    throw "No VM public IP given. Set VmPublicIp in $ConfigPath, or pass it via -VmPublicIp."
}
if (-not $SshPrivateKeyPath) {
    throw "No .pem file found in $ScriptDir. Put the SSH private key from the VM's setup there."
}
if (-not (Test-Path $SshPrivateKeyPath)) {
    throw "SSH private key not found at $SshPrivateKeyPath. Download it from the Azure Portal VM creation step, or generate one with: ssh-keygen -t rsa -b 4096"
}
$packages = Get-ChildItem -Path $PackagePath -Filter "*.tgz"
if (-not $packages) {
    throw "No .tgz packages found in $PackagePath"
}

Set-PemKeyPermissions -SshPrivateKeyPath $SshPrivateKeyPath

# Native commands (ssh/scp) write routine, harmless messages to stderr (e.g. "added host key").
# Under $ErrorActionPreference = "Stop" those get turned into terminating errors, so switch to
# "Continue" from here on; Invoke-Native/-WithRetry check exit codes explicitly instead of relying
# on PowerShell's automatic error conversion.
$ErrorActionPreference = "Continue"

$sshOpts = New-SshOpts -SshPrivateKeyPath $SshPrivateKeyPath
$target = "$AdminUsername@$VmPublicIp"

Wait-SshConnected -SshOpts $sshOpts -Target $target

Write-Host "Installing OS prerequisites..."
# Debian/Ubuntu (apt-get) and RHEL/CentOS (dnf) need different package managers and, for
# libtirpc, a different package name (libtirpc3 vs libtirpc) -- detected at runtime so the same
# script works on either family rather than needing a per-distro copy of this one command.
$prereqCmd = @'
if command -v dnf >/dev/null 2>&1; then
  sudo dnf install -y zstd libtirpc openssl
elif command -v apt-get >/dev/null 2>&1; then
  sudo apt-get update -qq && sudo apt-get install -y -qq libtirpc3 zstd openssl
else
  echo "No supported package manager (dnf or apt-get) found on this VM" >&2
  exit 1
fi
'@
$exitCode = Invoke-NativeWithRetry -Exe "ssh" -ArgList ($sshOpts + @($target, $prereqCmd)) -TimeoutSeconds 300
if ($exitCode -ne 0) { throw "Installing OS prerequisites failed (exit code $exitCode)." }

Write-Host "Pushing packages: $($packages.Name -join ', ')"
$exitCode = Invoke-NativeWithRetry -Exe "ssh" -ArgList ($sshOpts + @($target, "mkdir -p ~/mshe-packages")) -TimeoutSeconds 30
if ($exitCode -ne 0) { throw "Creating ~/mshe-packages on the VM failed (exit code $exitCode)." }
$exitCode = Invoke-NativeWithRetry -Exe "scp" -ArgList ($sshOpts + $packages.FullName + "${target}:~/mshe-packages/") -TimeoutSeconds 600
if ($exitCode -ne 0) { throw "Copying packages to the VM failed (exit code $exitCode)." }

Write-Host "Installing MIKE_Common, MIKE_SHE, MIKE+..."
$installCmd = @'
set -e
unset MIKE_HOME
INSTALL=$HOME/MIKE/2027
cd ~/mshe-packages
for p in MIKE_Common MIKE_SHE MIKE+; do
  tar -xzf ${p}_*.tgz
  ( cd ${p}_*/ && ./install.sh -e -i "$INSTALL" --license-none )
done
echo "source $INSTALL/mikevars.sh" >> ~/.bashrc
echo "export PlatformEnvironmentMZ=prod" >> ~/.bashrc
'@
# Only 2 attempts here (not the default 3): install.sh is not known to be idempotent, so retrying
# it unnecessarily after a real (non-timeout) failure is avoided by Invoke-NativeWithRetry already,
# but a long non-idempotent step is also not something to retry too many times on mere timeouts.
$exitCode = Invoke-NativeWithRetry -Exe "ssh" -ArgList ($sshOpts + @($target, $installCmd)) -TimeoutSeconds 900 -MaxAttempts 2
if ($exitCode -ne 0) { throw "Remote install.sh steps failed (exit code $exitCode). Check the output above." }

if ($LicenseServerId) {
    Write-Host "Configuring internet licence..."
    # LicenseManagerCLI's trusted storage is an internal, encrypted store -- it is populated only
    # by actually running "-set" and is not read from a hand-written JSON file dropped into
    # ~/.AppData/DHI/LicSys/. Writing such a file directly left trusted storage at its default
    # (DEMO) and made "LicenseManagerCLI -get" report "License information stored in trusted
    # storage: DEMO mode" even though LicenseServerId/LicenseUserId were set.
    $licenseCmd = @'
source $HOME/MIKE/2027/mikevars.sh && LicenseManagerCLI -set -licenseType INTERNET -producer flex13062 -domain eu -server '__SERVER__' -user '__USER__'
'@
    $licenseCmd = $licenseCmd.Replace('__SERVER__', $LicenseServerId).Replace('__USER__', $LicenseUserId)
    $exitCode = Invoke-NativeWithRetry -Exe "ssh" -ArgList ($sshOpts + @($target, $licenseCmd)) -TimeoutSeconds 60
    if ($exitCode -ne 0) { throw "Setting the internet licence on the VM failed (exit code $exitCode)." }
    Invoke-NativeWithRetry -Exe "ssh" -ArgList ($sshOpts + @($target, "source `$HOME/MIKE/2027/mikevars.sh && LicenseManagerCLI -get")) -TimeoutSeconds 60 | Out-Null
}

Write-Host ""
Write-Host "done"
