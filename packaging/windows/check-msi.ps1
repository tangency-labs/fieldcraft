<#
.SYNOPSIS
  Install the FieldCraft MSI silently, check what it installed, reinstall it and remove it:
  once for the current user and once for everyone.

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
$Log = Join-Path ([IO.Path]::GetTempPath()) 'fieldcraft-msi.log'

function Invoke-Msi([string] $Action, [string[]] $Scope, [string] $What) {
  $p = Start-Process msiexec.exe -ArgumentList (@($Action, "`"$Msi`"", '/qn', '/norestart', '/l*v', "`"$Log`"") + $Scope) -Wait -PassThru
  if ($p.ExitCode -ne 0) {
    Get-Content $Log -Tail 60 | Write-Output
    throw "$What failed with exit code $($p.ExitCode)"
  }
  Write-Output "ok $What"
}
function Get-PathEntry($Copy) {
  @([Environment]::GetEnvironmentVariable('Path', $Copy.Path) -split ';' | Where-Object { $_.TrimEnd('\') -eq $Copy.Dir })
}
function Assert-Installed($Copy) {
  $Dir = $Copy.Dir
  foreach ($f in 'fieldcraft.exe', 'fieldcraft-cli.exe', 'README.md', 'LICENSE-MIT', 'LICENSE-APACHE', 'NOTICE', 'THIRD-PARTY-LICENSES.txt', 'installed-by-msi.txt') {
    if (-not (Test-Path (Join-Path $Dir $f))) { throw "the MSI did not install $f" }
  }
  if (-not (Test-Path $Copy.Shortcut)) { throw 'the MSI made no Start menu shortcut' }
  $n = (Get-PathEntry $Copy).Count
  if ($n -ne 1) { throw "$Dir is on the $($Copy.Path) PATH $n times, expected once" }
  $reported = "$(& (Join-Path $Dir 'fieldcraft-cli.exe') --version)".Trim()
  if ($reported -ne $Expected) { throw "the installed CLI printed '$reported', not '$Expected'" }
}

# A silent install is for the current user; ALLUSERS=1 is for everyone.
$User = @{
  Name = 'only for me'; Scope = @(); Path = 'User'
  Dir = Join-Path $env:LOCALAPPDATA 'Programs\FieldCraft'
  Shortcut = Join-Path $env:APPDATA 'Microsoft\Windows\Start Menu\Programs\FieldCraft.lnk'
}
$Machine = @{
  Name = 'everyone'; Scope = @('ALLUSERS=1'); Path = 'Machine'
  Dir = Join-Path $env:ProgramFiles 'FieldCraft'
  Shortcut = Join-Path $env:ProgramData 'Microsoft\Windows\Start Menu\Programs\FieldCraft.lnk'
}
foreach ($p in $User.Dir, $Machine.Dir, 'HKCU:\Software\FieldCraft', 'HKLM:\Software\FieldCraft') {
  if (Test-Path $p) { throw "$p already exists: run this on a clean machine" }
}

foreach ($pair in @(@($User, $Machine), @($Machine, $User))) {
  $copy, $other = $pair
  Invoke-Msi '/i' $copy.Scope "install, $($copy.Name)"
  Assert-Installed $copy
  Remove-Item (Join-Path $copy.Dir 'fieldcraft-cli.exe')
  Invoke-Msi '/famus' $copy.Scope "reinstall, $($copy.Name)"
  Assert-Installed $copy
  Invoke-Msi '/x' $copy.Scope "uninstall, $($copy.Name)"
  if (Test-Path $copy.Dir) { throw "uninstalling left $($copy.Dir) behind: $((Get-ChildItem $copy.Dir).Name -join ', ')" }
  if (Test-Path $copy.Shortcut) { throw 'uninstalling left the Start menu shortcut' }
  if ((Get-PathEntry $copy).Count -ne 0) { throw "uninstalling left $($copy.Dir) on the PATH" }
  if ((Test-Path $other.Dir) -or (Test-Path $other.Shortcut)) { throw "installing for $($copy.Name) also wrote the other scope's files" }
}
Write-Output 'ok nothing left behind'
