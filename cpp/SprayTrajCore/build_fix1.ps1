$ErrorActionPreference = 'Continue'
$msvc = 'D:\Program Files\Microsoft Visual Studio\2022\Community\VC\Tools\MSVC\14.44.35207'
$sdk  = 'C:\Program Files (x86)\Windows Kits\10'
$sdkv = '10.0.26100.0'
$env:PATH = "$msvc\bin\Hostx64\x64;$env:PATH"
$env:INCLUDE = "$msvc\include;$sdk\Include\$sdkv\ucrt;$sdk\Include\$sdkv\um;$sdk\Include\$sdkv\shared;$sdk\Include\$sdkv\winrt"
$env:LIB = "$msvc\lib\x64;$sdk\Lib\$sdkv\ucrt\x64;$sdk\Lib\$sdkv\um\x64"
$src = $PSScriptRoot
$out = Join-Path $src 'build_fix1'
New-Item -ItemType Directory -Force $out | Out-Null
Push-Location $src

Write-Output "=== CORE ==="
& cl.exe /nologo /c /O2 /std:c++17 /utf-8 /MD /EHsc /DSPRAYTRAJ_EXPORTS /D_CRT_SECURE_NO_WARNINGS /I. /Fo:"$out\" spray_traj.cpp robot_safety.cpp spray_export.cpp jitter_eval.cpp stamp.cpp
Write-Output "CL_CORE=$LASTEXITCODE"
if ($LASTEXITCODE -ne 0) { Pop-Location; exit 1 }

& link.exe /nologo /DLL /OUT:"$out\SprayTraj.dll" "$out\spray_traj.obj" "$out\robot_safety.obj" "$out\spray_export.obj" "$out\jitter_eval.obj" "$out\stamp.obj"
Write-Output "LINK_DLL=$LASTEXITCODE"

Write-Output "=== TOOLS ==="
& cl.exe /nologo /c /O2 /std:c++17 /utf-8 /MD /EHsc /D_CRT_SECURE_NO_WARNINGS /I. /Fo:"$out\" jitter_report.cpp jitter_tests.cpp
Write-Output "CL_TOOLS=$LASTEXITCODE"
if ($LASTEXITCODE -ne 0) { Pop-Location; exit 2 }

& link.exe /nologo /OUT:"$out\spray_jitter_report.exe" "$out\jitter_report.obj" "$out\SprayTraj.lib"
Write-Output "LINK_RPT=$LASTEXITCODE"
& link.exe /nologo /OUT:"$out\spray_jitter_tests.exe" "$out\jitter_tests.obj" "$out\SprayTraj.lib"
Write-Output "LINK_TESTS=$LASTEXITCODE"
Pop-Location
Get-ChildItem $out -Filter *.exe | Select-Object Name,Length
Write-Output "BUILD_DONE"
