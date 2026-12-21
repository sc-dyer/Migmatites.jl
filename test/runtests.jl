using TestItemRunner
# using CSV

@run_package_tests

include("opensystem_test.jl")
include("closedsystem_test.jl")
include("meltpath_test.jl")
include("partition_test.jl")
