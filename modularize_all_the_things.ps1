$location = Get-Location
Push-Location ..\Principia
&"$location\sourcerer\bin\Release\net9.0\sourcerer.exe" `
    modularizer `
    --project:astronomy `
    --project:base `
    --project:benchmarks `
    --project:functions `
    --project:geometry `
    --project:graphics `
    --project:integrators `
    --project:journal `
    --project:ksp_plugin `
    --project:mathematica `
    --project:nanobenchmarks `
    --project:numerics `
    --project:physics `
    --project:quantities `
    --project:testing_utilities `
    --project:tools `
    --header_unit:check_well_formedness.hpp `
    --header_unit:golden_graphs.hpp `
    --header_unit:golden_graphs_body.hpp `
    --header_unit:interface.hpp `
    --header_unit:macros.hpp `
    --header_unit:matchers.hpp `
    --header_unit:optional_serialization.hpp `
    --header_unit:osaca.hpp `
    --header_unit:status_utilities.hpp `
    --header_unit:stoppable_thread.hpp `
    --header_unit:stoppable_thread_body.hpp `
    --extra_header:body.hpp `
    --extra_header:massive_body.hpp `
    --extra_header:massless_body.hpp `
    --extra_header:oblate_body.hpp `
    --extra_header:rotating_body.hpp `
    --dry_run:false
Pop-Location