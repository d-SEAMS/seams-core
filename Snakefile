# Engine records this repository regenerates. The d-SEAMS 2.0 paper
# campaign, its figure and table rules, lives in the paper repository.

# Engine end-to-end records. Each engine may need its own toolchain, so
# E2E_BUILD_<ENGINE> names the d-SEAMS build directory (default build) and
# E2E_SHELL_<ENGINE> a command prefix that sets up the engine, for example
# one that sources a module environment. <ENGINE> is upper case with - as _.
# An engine that is not found is a skip row in the table.
import os

ENGINES_E2E = ["lammps", "lammps-np2", "plumed", "gromacs", "gromacs-plumed", "openmm"]


def _e2e_env(engine, kind, default):
    return os.environ.get(f"E2E_{kind}_{engine.upper().replace('-', '_')}", default)


rule engine_e2e:
    input:
        "scripts/engines_e2e.py",
        "engines/e2e_common.py",
    output:
        "data/engines-e2e/{engine}.json",
    wildcard_constraints:
        engine="|".join(ENGINES_E2E),
    params:
        build=lambda w: _e2e_env(w.engine, "BUILD", "build"),
        shell=lambda w: _e2e_env(w.engine, "SHELL", ""),
    shell:
        "{params.shell} python3 scripts/engines_e2e.py run {wildcards.engine} "
        "{params.build} {output}"


rule engines_e2e:
    input:
        expand("data/engines-e2e/{engine}.json", engine=ENGINES_E2E),
    output:
        "data/engines-e2e.csv",
    shell:
        "python3 scripts/engines_e2e.py table {input} --out {output}"


# Ideal ice Ic, cutoff 3.5 A, King's shortest-path rings and q_6.
# One core, twenty rounds, no pre-warm. FAS_SEAMS_PYTHON, FAS220_PYTHON
# and FAS230_PYTHON select the interpreters.
rule fas230_samples:
    input:
        "scripts/h2h_fas230.py",
        "scripts/h2h_fas230_summary.py",
        "scripts/h2h_fastatomstruct.py",
        "scripts/h2h_watch.py",
        "scripts/h2h_protocol.py",
        "scripts/release_build.py",
    output:
        "benchmarks/fas230-samples.csv",
        "benchmarks/fas230-lscpu.txt",
    shell:
        "\"${{FAS_SEAMS_PYTHON:-python3}}\" scripts/h2h_fas230.py "
        "--samples {output[0]} --lscpu {output[1]}"


rule fas230_summary:
    input:
        samples="benchmarks/fas230-samples.csv",
        script="scripts/h2h_fas230_summary.py",
    output:
        "benchmarks/fas230-summary.csv",
    shell:
        "python3 {input.script} --samples {input.samples} --summary {output}"

# Head-to-head campaign: d-SEAMS against freud, OVITO and the other tools
# scripts/h2h_campaign.py covers, for neighbour lists and ring statistics on
# water and ice from 136 to 110592 molecules, and the timing lanes of the
# asv suite in benchmarks/. Every rule runs one subcommand of that script and
# writes a done marker under bbdir-h2h/<stamp>/. The samples go to
# data/h2h-campaign/<stamp>.jsonl. That record is append-only and is not a
# Snakemake output, so Snakemake never deletes it. A rule that is interrupted
# and run again resumes its run and skips the samples already recorded.
#
# The rules form one chain so that nothing else shares the machine, and each
# claims every core Snakemake has. Every single-core rule pins to the same
# h2h_core (default 0) with no warm-up call. The arms and the cells
# interleave round by round and the odd rounds run in reverse (n>=12).
# d-SEAMS is measured twice in every cell, as its own A/A band. asv runs one
# invocation per sample.
#
#   snakemake --cores 1 h2h_campaign --config h2h_stamp=2026-11-18-r2
#
# Config: h2h_stamp names the run and the record (default today),
# h2h_core the pinned CPU id for campaign and single-core lane runs (default 0),
# h2h_rounds the rounds of the head-to-heads and lanes (default 12, at least 12),
# h2h_asv_rounds the rounds of the asv cross-check of the head-to-heads
# (default 12). h2h_attempt is a suffix such as -2 for the run ids, the raw logs
# and the done markers of h2h_lanes, h2h_asv and h2h_inventory.
# H2H_OVITO_LD_LIBRARY_PATH, when set, is added to the library path of the
# OVITO arms only.
import datetime

H2H_STAMP = str(config.get("h2h_stamp", datetime.date.today().isoformat()))
H2H_CORE = str(config.get("h2h_core", "0"))
H2H_ROUNDS = int(config.get("h2h_rounds", 12))
H2H_ASV_ROUNDS = int(config.get("h2h_asv_rounds", 12))
H2H_ATTEMPT = str(config.get("h2h_attempt", ""))
H2H_DIR = f"bbdir-h2h/{H2H_STAMP}"
H2H_RECORD = f"data/h2h-campaign/{H2H_STAMP}.jsonl"
H2H_COMMON = (
    f"--stamp {H2H_STAMP} --core {H2H_CORE} --record {H2H_RECORD} --resume --verbose"
)


def _h2h_args(name, attempt=""):
    tag = f"{name}{attempt}"
    return (
        f"{H2H_COMMON} --run-id {H2H_STAMP}-{tag} "
        f"--raw {H2H_DIR}/raw/{tag} --work {H2H_DIR}/work/{tag}"
    )


rule h2h_release_build:
    output:
        f"{H2H_DIR}/release-build.done",
    threads: 1000
    shell:
        "python3 scripts/release_build.py && touch {output}"


rule h2h_neighbours:
    input:
        rules.h2h_release_build.output,
    output:
        f"{H2H_DIR}/neighbours.done",
    threads: 1000
    params:
        args=_h2h_args("neighbours"),
    shell:
        "python3 scripts/h2h_campaign.py run --head-to-head neighbours "
        f"--rounds {H2H_ROUNDS} {{params.args}} --marker {{output}}"


rule h2h_rings:
    input:
        rules.h2h_neighbours.output,
    output:
        f"{H2H_DIR}/rings.done",
    threads: 1000
    params:
        args=_h2h_args("rings"),
    shell:
        "python3 scripts/h2h_campaign.py run --head-to-head rings "
        f"--rounds {H2H_ROUNDS} {{params.args}} --marker {{output}}"


rule h2h_lanes:
    input:
        rules.h2h_rings.output,
    output:
        f"{H2H_DIR}/lanes{H2H_ATTEMPT}.done",
    threads: 1000
    params:
        args=_h2h_args("lanes", H2H_ATTEMPT),
    shell:
        "python3 scripts/h2h_campaign.py lanes --lanes kernel,rings,scaling "
        f"--rounds {H2H_ROUNDS} {{params.args}} --marker {{output}}"


rule h2h_asv:
    input:
        rules.h2h_lanes.output,
    output:
        f"{H2H_DIR}/asv{H2H_ATTEMPT}.done",
    threads: 1000
    params:
        args=_h2h_args("asv", H2H_ATTEMPT),
    shell:
        "python3 scripts/h2h_campaign.py lanes --lanes h2h "
        f"--rounds {H2H_ASV_ROUNDS} {{params.args}} --marker {{output}}"


rule h2h_inventory:
    input:
        rules.h2h_asv.output,
    output:
        f"{H2H_DIR}/inventory{H2H_ATTEMPT}.done",
    threads: 1000
    params:
        args=_h2h_args("inventory", H2H_ATTEMPT),
    shell:
        "python3 scripts/h2h_campaign.py lanes --lanes inventory --rounds 1 "
        "--min-rounds 1 --timeout 300 {params.args} --marker {output}"


rule h2h_summary:
    input:
        rules.h2h_inventory.output,
    output:
        f"data/h2h-campaign/{H2H_STAMP}.md",
    params:
        record=H2H_RECORD,
    shell:
        "python3 scripts/h2h_campaign.py summary --record {params.record} > {output}"


rule h2h_campaign:
    input:
        rules.h2h_summary.output,


# Voronoi head-to-head: seams_voronoi_find volumes and voronoiFacetWeights
# at 3.5 against the base revision, freud and OVITO on the same frames.
# bench/voronoi_h2h.py runs every arm of one system round by round, each in
# its own process on voronoi_core with one thread, the odd rounds reversed,
# and keeps the per-frame times of every arm under bbdir-voronoi/<stamp>/raw.
# The samples go to data/voronoi-h2h/<stamp>.jsonl, append-only like the
# head-to-head record above, and a rule run again resumes from it. The asv
# rule runs benchmarks/voronoi.py on the first frames of the same systems.
# The base arm is a release build of voronoi_base in a worktree under
# bbdir-voronoi/, with the bench driver of this tree added. The builds and
# timings hold bbdir-voronoi/core.lock, so none of them overlap even when
# Snakemake 9.15 starts two jobs on --cores 1 after a job that ends at once.
#
#   pixi run -e repro snakemake --cores 1 voronoi_campaign
#
# Each config key has a default.
# voronoi_stamp names the run and the record.
# An absent voronoi_stamp uses today's date.
# voronoi_core is the pinned CPU id, and the default is 0.
# voronoi_rounds is the round count per system, and the default is 12.
# voronoi_asv_rounds is the asv round count, and the default is 6.
# voronoi_base is the base revision.
# voronoi_arms adds more seams arms as LABEL=BUILD pairs, separated by
# commas.
# voronoi_traj_dir is the directory of the fetched trajectories.
# The default directory is input/traj.
# voronoi_systems names a comma-separated subset of the eight systems.
# The default subset is every system.
# voronoi_shell is the command prefix for the default pixi environment.
VORONOI_STAMP = str(config.get("voronoi_stamp", datetime.date.today().isoformat()))
VORONOI_CORE = str(config.get("voronoi_core", "0"))
VORONOI_ROUNDS = int(config.get("voronoi_rounds", 12))
VORONOI_ASV_ROUNDS = int(config.get("voronoi_asv_rounds", 6))
VORONOI_BASE = str(config.get("voronoi_base", "4e0691d99f901c6e4b286ccb03593c8b38740272"))
VORONOI_ARMS = [arm for arm in str(config.get("voronoi_arms", "")).split(",") if arm]
VORONOI_TRAJ = str(config.get("voronoi_traj_dir", "input/traj"))
VORONOI_SHELL = str(config.get("voronoi_shell", "pixi run -e default"))
VORONOI_DIR = f"bbdir-voronoi/{VORONOI_STAMP}"
VORONOI_RECORD = f"data/voronoi-h2h/{VORONOI_STAMP}.jsonl"
VORONOI_BASE_SRC = f"bbdir-voronoi/base-{VORONOI_BASE[:12]}"
VORONOI_BASE_BUILD = f"{VORONOI_BASE_SRC}/bbdir-release"
VORONOI_TARGETS = "src/libyodaLib.so src/libseams.so bench/seams_voronoi_frames"
VORONOI_LOCK = "mkdir -p bbdir-voronoi\nexec 9>bbdir-voronoi/core.lock\nflock 9\n"
# System: trajectory, frame stride, frames, passes per process.
VORONOI_SYSTEMS = {
    "nanotube_240": ("dump-240-square.lammpstrj", 1, 40, 1),
    "water_320": ("dump-320.lammpstrj", 1, 8, 1),
    "monolayer": ("dump-6-320-310.lammpstrj", 100, 8, 1),
    "dump_bcc": ("dump-bcc.lammpstrj", 1, 60, 1),
    "dump_l": ("dump-l.lammpstrj", 1, 60, 1),
    "mW_cubic": ("mW_cubic.lammpstrj", 1, 10, 1),
    "nucleation": ("nucleation.lammpstrj", 1, 20, 1),
    "ice1h": ("ice1h.lammpstrj", 1, 1, 25),
}
_voronoi_only = [name for name in str(config.get("voronoi_systems", "")).split(",") if name]
if _voronoi_only:
    _unknown = [name for name in _voronoi_only if name not in VORONOI_SYSTEMS]
    if _unknown:
        raise ValueError("unknown Voronoi system " + ",".join(_unknown))
    VORONOI_SYSTEMS = {name: VORONOI_SYSTEMS[name] for name in _voronoi_only}
VORONOI_FETCHED = [
    "dump-240-square.lammpstrj",
    "dump-320.lammpstrj",
    "dump-6-320-310.lammpstrj",
    "dump-bcc.lammpstrj",
    "dump-l.lammpstrj",
    "mW_cubic.lammpstrj",
    "nucleation.lammpstrj",
]


def _voronoi_traj(name):
    return f"{VORONOI_TRAJ}/{name}" if name in VORONOI_FETCHED else f"input/traj/{name}"


rule voronoi_input:
    output:
        f"{VORONOI_TRAJ}/{{name}}",
    wildcard_constraints:
        name="|".join(VORONOI_FETCHED).replace(".", r"\."),
    shell:
        f"python3 input/fetch.py {{wildcards.name}} --output-dir {VORONOI_TRAJ}"


rule voronoi_base_build:
    output:
        f"{VORONOI_BASE_SRC}/build.done",
    threads: 1000
    shell:
        VORONOI_LOCK
        + f"test -d {VORONOI_BASE_SRC}/src || "
        f"git worktree add --detach {VORONOI_BASE_SRC}/src {VORONOI_BASE}\n"
        f"cp bench/voronoi_frames.cpp bench/meson.build {VORONOI_BASE_SRC}/src/bench/\n"
        f"test -d {VORONOI_BASE_BUILD}/meson-info || {VORONOI_SHELL} meson setup "
        f"{VORONOI_BASE_BUILD} {VORONOI_BASE_SRC}/src -Dbuildtype=release -Doptimization=3\n"
        f"{VORONOI_SHELL} ninja -C {VORONOI_BASE_BUILD} {VORONOI_TARGETS}\n"
        f"{VORONOI_SHELL} python3 scripts/release_build.py "
        f"--lib {VORONOI_BASE_BUILD}/src/libseams.so\n"
        "touch {output}"


rule voronoi_tip_build:
    output:
        f"{VORONOI_DIR}/tip-build.done",
    threads: 1000
    shell:
        VORONOI_LOCK
        + f"test -d bbdir-release/meson-info || {VORONOI_SHELL} meson setup "
        "bbdir-release -Dbuildtype=release -Doptimization=3\n"
        f"{VORONOI_SHELL} ninja -C bbdir-release {VORONOI_TARGETS}\n"
        f"{VORONOI_SHELL} python3 scripts/release_build.py --lib bbdir-release/src/libseams.so\n"
        "touch {output}"


rule voronoi_h2h:
    input:
        rules.voronoi_base_build.output,
        rules.voronoi_tip_build.output,
        "bench/voronoi_h2h.py",
        traj=lambda w: _voronoi_traj(VORONOI_SYSTEMS[w.system][0]),
    output:
        f"{VORONOI_DIR}/{{system}}.done",
    wildcard_constraints:
        system="|".join(VORONOI_SYSTEMS),
    threads: 1000
    params:
        stride=lambda w: VORONOI_SYSTEMS[w.system][1],
        frames=lambda w: VORONOI_SYSTEMS[w.system][2],
        reps=lambda w: VORONOI_SYSTEMS[w.system][3],
        arms=" ".join(
            [f"--arm base={VORONOI_BASE_BUILD}", "--arm tip=bbdir-release"]
            + [f"--arm {arm}" for arm in VORONOI_ARMS]
            + ["--arm freud", "--arm ovito"]
        ),
    shell:
        VORONOI_LOCK
        + f"{VORONOI_SHELL} python3 bench/voronoi_h2h.py run --frame {{wildcards.system}} "
        "--dump {input.traj} --stride {params.stride} --frames {params.frames} "
        f"--reps {{params.reps}} --rounds {VORONOI_ROUNDS} --core {VORONOI_CORE} "
        f"{{params.arms}} --raw {VORONOI_DIR}/raw --work {VORONOI_DIR}/work "
        f"--record {VORONOI_RECORD} --resume --verbose\n"
        "touch {output}"


rule voronoi_asv:
    input:
        expand(f"{VORONOI_DIR}/{{system}}.done", system=VORONOI_SYSTEMS),
        "benchmarks/voronoi.py",
    output:
        f"data/voronoi-h2h/{VORONOI_STAMP}-asv.txt",
    threads: 1000
    params:
        arms=" ".join(
            [f"--arm {VORONOI_BASE}={VORONOI_BASE_BUILD}", "--arm HEAD=bbdir-release"]
        ),
    shell:
        VORONOI_LOCK
        + f"{VORONOI_SHELL} python3 bench/voronoi_h2h.py asv {{params.arms}} "
        f"--traj {VORONOI_TRAJ} --rounds {VORONOI_ASV_ROUNDS} --core {VORONOI_CORE} "
        f"--raw {VORONOI_DIR}/raw/asv --work {VORONOI_DIR}/work/asv > {{output}}"


rule voronoi_summary:
    input:
        expand(f"{VORONOI_DIR}/{{system}}.done", system=VORONOI_SYSTEMS),
    output:
        f"data/voronoi-h2h/{VORONOI_STAMP}.md",
    shell:
        f"python3 bench/voronoi_h2h.py summary --record {VORONOI_RECORD} > {{output}}"


rule voronoi_campaign:
    input:
        rules.voronoi_summary.output,
        rules.voronoi_asv.output,
