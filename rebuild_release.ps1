$ErrorActionPreference = "Stop"

$msbuild = &".\find_msbuild.ps1"

&$msbuild                           `
    "/t:Clean;Build"                `
    /m                              `
    /property:Configuration=Release `
    /property:Platform=x64_AVX_FMA  `
    Principia.sln

if (!$?) {
  exit 1
}
