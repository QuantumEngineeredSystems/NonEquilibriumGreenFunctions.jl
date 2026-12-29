using ParallelTestRunner
using NonEquilibriumGreenFunctions

testsuite = find_tests(@__DIR__)
filter!(((name, _),) -> !startswith(name, "quality/") && !startswith(name, "helpers/"), testsuite)

args = parse_args(ARGS)
filter_tests!(testsuite, args)
runtests(NonEquilibriumGreenFunctions, args; testsuite, exeflags = ["-O1"])
