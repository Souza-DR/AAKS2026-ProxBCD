# Runs of the experiments of the article: ProxBCD (q = 20) and ProxGrad (q = 1) on the record design.
#
#   julia --startup-file=no --project=. experiments/run.jl <plan> [name] [part] [nparts]
#
# plan = record  record round: record_tasks() (456 instances, 19 200 tasks, 38 400 runs),
#                eps_rel = 1e-4, work ≤ 5e4, at most 3600 s per run
#      | pilot   one starting point per configuration and version of the small size (48 tasks, 96 runs),
#                same parameters
# name = CSV prefix (default: the plan); with nparts > 1 the files are
# results/<name>_part<part>.{csv,meta.txt} and this process runs the tasks i with mod1(i, nparts) == part.
using ProxBCD

plan = length(ARGS) >= 1 ? ARGS[1] : "pilot"
name = length(ARGS) >= 2 ? ARGS[2] : plan
part = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 1
nparts = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 1
nparts > 1 && (name = name * "_part$part")     # one CSV per process (no concurrent appends)

# Budgets are deterministic (work, in full-pass units), so that the two methods of a task stay
# comparable across loads; max_time is only a safety net.
const BASE = ProxBCDOptions(max_work=5e4, max_time=3600.0)
const EPS_REL = 1e-4
tasks = plan == "record" ? record_tasks() :
        plan == "pilot" ? record_tasks(; seeds=1, starts=1, sizes=:small) :
        throw(ArgumentError("unknown plan $plan"))

# Warm-up, not recorded: one small run of each type of problem (SepPower, LpReg, FF1) with each
# version of h and each method, so that no measured time includes compilation.
for spec in ((family=:holder3, n=100), (family=:linpow, n=100, overlap=0.0), (family=:ff1, n=100)),
    v in (:V1, :V2box, :V2l1), method in METHODS
    run_one(merge(spec, (version=v,)), 1, method; eps_rel=EPS_REL, base=ProxBCDOptions(max_work=5e4, max_time=10.0))
end
run_plan(tasks; name=name, outdir=normpath(joinpath(@__DIR__, "..", "results")), base=BASE, eps_rel=EPS_REL,
         part=part, nparts=nparts)
