<#
.SYNOPSIS
  Install the FieldCraft MSI silently, check what it installed, reinstall it and remove it.

.DESCRIPTION
  Changes the machine it runs on and needs an administrator: made for the release job's runner.
  It refuses to start where FieldCraft is already installed.

.EXAMPLE
  pwsh packaging/windows/check-msi.ps1 -Msi dist/release/fieldcraft-0.11.0-windows-x64.msi -Version 0.11.0
#>
param([Parameter(Mandatory)][string] $Msi, [Parameter(Mandatory)][string] $Version)
$ErrorActionPreference = 'Stop'
$Msi = (Resolve-Path -LiteralPath $Msi).Path
$Expected = "fieldcraft-cli $Version"
$Dir = Join-Path $env:ProgramFiles 'FieldCraft'
$Shortcut = Join-Path $env:ProgramData 'Microsoft\Windows\Start Menu\Programs\FieldCraft.lnk'
$Log = Join-Path ([IO.Path]::GetTempPath()) 'fieldcraft-msi.log'
if ((Test-Path $Dir) -or (Test-Path 'HKLM:\Software\FieldCraft')) { throw 'FieldCraft is already installed: run this on a clean machine' }

function Invoke-Msi([string] $Action, [string] $What) {
  $p = Start-Process msiexec.exe -ArgumentList $Action, "`"$Msi`"", '/qn', '/norestart', '/l*v', "`"$Log`"" -Wait -PassThru
  if ($p.ExitCode -ne 0) {
    Get-Content $Log -Tail 60 | Write-Output
    throw "$What failed with exit code $($p.ExitCode)"
  }
  Write-Output "ok $What"
}
function Get-PathEntry { @([Environment]::GetEnvironmentVariable('Path', 'Machine') -split ';' | Where-Object { $_.TrimEnd('\') -eq $Dir }) }
function Assert-Installed {
  foreach ($f in 'fieldcraft.exe', 'fieldcraft-cli.exe', 'README.md', 'LICENSE-MIT', 'LICENSE-APACHE', 'NOTICE', 'THIRD-PARTY-LICENSES.txt', 'installed-by-msi.txt') {
    if (-not (Test-Path (Join-Path $Dir $f))) { throw "the MSI did not install $f" }
  }
  if (-not (Test-Path $Shortcut)) { throw 'the MSI made no Start menu shortcut' }
  if ((Get-PathEntry).Count -ne 1) { throw "$Dir is on the system PATH $((Get-PathEntry).Count) times, expected once" }
  $reported = "$(& (Join-Path $Dir 'fieldcraft-cli.exe') --version)".Trim()
  if ($reported -ne $Expected) { throw "the installed CLI printed '$reported', not '$Expected'" }
}

Invoke-Msi '/i' 'install'
Assert-Installed
Remove-Item (Join-Path $Dir 'fieldcraft-cli.exe')
Invoke-Msi '/famus' 'reinstall'
Assert-Installed
Invoke-Msi '/x' 'uninstall'
if (Test-Path $Dir) { throw "uninstalling left $Dir behind: $((Get-ChildItem $Dir).Name -join ', ')" }
if (Test-Path $Shortcut) { throw 'uninstalling left the Start menu shortcut' }
if ((Get-PathEntry).Count -ne 0) { throw "uninstalling left $Dir on the system PATH" }
Write-Output 'ok nothing left behind'
