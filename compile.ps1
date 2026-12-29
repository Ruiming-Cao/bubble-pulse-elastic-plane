param([switch]$SignificanceOnly,[string]$EngineRoot=(Join-Path $PSScriptRoot 'work\texengine'))
$ErrorActionPreference='Stop'
$base=$PSScriptRoot
if([IO.Path]::GetPathRoot($base) -ieq 'C:\'){throw 'Use a non-system drive for this project.'}
foreach ($folder in 'work\tmp','work\localconfig','work\localdata','work\cache','work\mpl') {
  New-Item -ItemType Directory -Force -Path (Join-Path $base $folder) | Out-Null
}
$root=(Resolve-Path -LiteralPath $EngineRoot).Path
if([IO.Path]::GetPathRoot($root) -ine [IO.Path]::GetPathRoot($base)){throw 'The engine and project must be on the same non-system drive.'}
$binDir=Join-Path $root 'miktex\bin\x64'
$bin=Join-Path $binDir 'pdflatex.exe'
$bib=Join-Path $binDir 'bibtex.exe'
if(!(Test-Path -LiteralPath $bin) -or !(Test-Path -LiteralPath $bib)){throw 'No local typesetting engine.'}
$env:Path="$binDir;$env:WINDIR\System32;$env:WINDIR"
$env:USERPROFILE=$env:HOME="$base\work\localdata"
$env:PROGRAMDATA="$base\work\localconfig"
$env:MIKTEX_AUTOINSTALL='0'
$env:TEMP=$env:TMP=$env:TMPDIR=$env:MIKTEX_LOG_DIR="$base\work\tmp"
$env:XDG_CACHE_HOME=$env:TEXMFVAR=$env:TEXMFCONFIG=$env:TEXMFCACHE="$base\work\cache"
$env:TEXMFOUTPUT="$base\work\tmp"
if($bin -match 'MiKTeX'){
  $env:MIKTEX_USERDATA=$env:MIKTEX_COMMONDATA=$env:LOCALAPPDATA="$base\work\localdata"
  $env:MIKTEX_USERCONFIG=$env:MIKTEX_COMMONCONFIG=$env:APPDATA="$base\work\localconfig"
  $env:MIKTEX_USERINSTALL=$env:MIKTEX_COMMONINSTALL=$root
}
function Invoke-PaperTypesetting([string]$Stem) {
  $argsList=@('-interaction=nonstopmode','-halt-on-error','-no-shell-escape','-recorder',"$Stem.tex")
  if ($bin -match 'MiKTeX') {$argsList=@('--disable-installer')+$argsList}
  & $bin @argsList | Select-Object -Last 4
  if($LASTEXITCODE -ne 0){throw "pdflatex failed for $Stem. See paper/$Stem.log"}
}
Push-Location -LiteralPath (Join-Path $base 'paper')
try {
  if(!$SignificanceOnly) {
    Invoke-PaperTypesetting 'main'
    & $bib main
    if($LASTEXITCODE -ne 0){throw 'bibtex failed'}
    Invoke-PaperTypesetting 'main'
    Invoke-PaperTypesetting 'main'
    if(Select-String -LiteralPath 'main.log' -SimpleMatch -Pattern 'Rerun to get cross-references right'){
      Invoke-PaperTypesetting 'main'
    }
    if(Select-String -LiteralPath 'main.log' -Pattern 'Rerun to get cross-references right|Missing character|Overfull \\vbox|undefined references|undefined citations|multiply defined|Overfull \\hbox|^!'){throw 'Check TeX diagnostics.'}
    Copy-Item -LiteralPath 'main.pdf' -Destination '..\manuscript.pdf' -Force
  }
  Invoke-PaperTypesetting 'significance'
  Copy-Item -LiteralPath 'significance.pdf' -Destination '..\significance.pdf' -Force
} finally { Pop-Location }
