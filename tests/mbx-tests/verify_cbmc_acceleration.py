"""Exercise the built RASPA executable on the bundled CO2/Mg-MOF-74 example.

Usage: python tests/mbx-tests/verify_cbmc_acceleration.py /path/to/raspa3 /path/to/new/output
"""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import shutil
import subprocess

def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))

def log_rows(case):
    with (case/"output"/"energy_terms.s0.csv").open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))

def output_file(case, pattern):
    result, = (case/"output").glob(pattern)
    return result

def run(binary, source, case, host, memo, block, cycles, attempts):
    case.mkdir()
    for name in ("co2.json", "force_field.json", "mbx.json", "Mg_MOF74_pacman.cif"):
        shutil.copyfile(source/name, case/name)
    config = read_json(source/"simulation.json")
    config.update(NumberOfInitializationCycles=0, NumberOfEquilibrationCycles=0,
                  NumberOfProductionCycles=cycles, PrintEvery=1, RandomSeed=20261206)
    config["Systems"][0].update(MBXCacheFrameworkField=host, MBXReuseStateEnergy=memo,
                                MBXCBMCBlockLength=block, OutputPDBMovie=False,
                                ComputeDensityGrid=False, PrintEnergyTerms=True)
    config["Components"][0]["CreateNumberOfMolecules"] = 3
    (case/"simulation.json").write_text(json.dumps(config,indent=2)+"\n",encoding="utf-8")
    env = {k:v for k,v in os.environ.items() if not k.startswith("RASPA_MBX_")}
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               RASPA_MBX_STEPS_PER_CYCLE=str(attempts), RASPA_MBX_TRACE_BLOCKS="1")
    with (case/"stdout.log").open("w") as out, (case/"stderr.log").open("w") as err:
        subprocess.run([binary],cwd=case,env=env,stdout=out,stderr=err,check=True)

def check_exact(reference, accelerated):
    base, fast = log_rows(reference), log_rows(accelerated)
    assert base and [(r["type"],r["N"]) for r in base] == [(r["type"],r["N"]) for r in fast]
    max_difference = max(abs(float(a["total"])-float(b["total"])) for a,b in zip(base,fast))
    assert max_difference < 1.e-5, max_difference  # native RASPA energy units
    for a,b in zip(base,fast):
        assert math.isclose(float(a["Pacc"]),float(b["Pacc"]),rel_tol=1.e-6,abs_tol=1.e-12)
    assert read_json(output_file(reference,"restart_*.json")) == read_json(output_file(accelerated,"restart_*.json"))
    return len(base), max_difference

def check_blocks(case, cycles):
    lines = [line.split(",")[1:] for line in (case/"stdout.log").read_text().splitlines()
             if line.startswith("MBX_BLOCK,")]
    assert len(lines) == cycles
    previous = None
    for fields in lines:
        n0,n1,n2,ni,nd = map(int,fields[2:7])
        log_ratio, uniform = map(float,fields[9:11])
        accepted = bool(int(fields[11]))
        before,trial,retained = fields[12:15]
        assert n1 == n0+ni-nd and n2 == (n1 if accepted else n0)
        assert (uniform == 0 or math.log(uniform) < min(0.0,log_ratio)) == accepted
        assert retained == (trial if accepted else before)
        if previous: assert (n0,before) == previous
        previous = (n2,retained)
    data = read_json(output_file(case,"output*.json"))["output"]
    drift_k = data["drift"]["Total potential energy [K]"]
    assert abs(drift_k) < 1.e-5, drift_k
    return sum(int(fields[11]) for fields in lines), drift_k

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary",type=Path)
    parser.add_argument("output",type=Path,help="new directory for inputs and logs")
    args=parser.parse_args()
    binary=args.binary.resolve(strict=True)
    root=args.output.resolve()
    root.mkdir(parents=True,exist_ok=False)
    source=Path(__file__).resolve().parents[2]/"examples/raspa3_mbx/6_gcmc_co2_mg_mof74"
    cycles, attempts = 3, 10
    for name,host,memo,block in (("reference",False,False,0),("host",True,False,0),
                                  ("memo",False,True,0),("both",True,True,0),("block",True,True,attempts)):
        run(binary,source,root/name,host,memo,block,cycles,attempts)
        if name=="block": print(name, "accepted blocks and recomputed drift (K)",check_blocks(root/name,cycles))
        elif name!="reference": print(name,"matched accepted rows and max native energy difference",check_exact(root/"reference",root/name))
    # Both jobs make exactly 30 selections. Six-move blocks cross five-move
    # reporting boundaries and may finish more than once in a ten-move cycle.
    block = 6
    paths = []
    for stride, cycles in ((5, 6), (10, 3)):
        case = root / f"block6-report{stride}"
        run(binary, source, case, True, True, block, cycles, stride)
        check_blocks(case, 5)
        records = [row.split(",") for row in (case / "stdout.log").read_text().splitlines()
                   if row.startswith("MBX_BLOCK,")]
        assert [int(row[1]) for row in records] == list(range(5))
        clocks = [line.split(",") for line in (case / "stdout.log").read_text().splitlines()
                  if line.startswith("MBX_BLOCK_CLOCK,")]
        assert len(clocks) == cycles
        for cycle, fields in enumerate(clocks):
            total = (cycle + 1) * stride
            assert [int(v) for v in fields[1:]] == [cycle, stride, total,
                total // block - (total-stride) // block, total // block, total % block]
        assert all(int(row[2]) == block for row in records)
        # Independent move stream: N, proposal RNG and hashes match regardless of reporting.
        paths.append([(row[3:8], row[11:16]) for row in records])
    assert paths[0] == paths[1]
    print("matched five complete six-selection blocks at both reporting intervals")

if __name__=="__main__":
    main()
