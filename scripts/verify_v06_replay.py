"""Check the user-reported counts, independent agreement, and deterministic replay."""

import argparse
import csv
import json
from pathlib import Path


FILES = ("independent.json","independent_leading.json","census.csv","leading_d7.csv","one_coefficients.csv",
         "observation.csv","orders.csv","atlas.json","locality-bound.svg","locality-bound.png")


def keyed(rows):
    return {tuple(int(row[key]) for key in ("distance","weight","radius")):row for row in rows}


def audit(root):
    independent = keyed(json.loads((root/"independent.json").read_text(encoding="utf-8")))
    with (root/"census.csv").open(encoding="utf-8",newline="") as stream:
        repository = keyed(csv.DictReader(stream))
    assert independent.keys()==repository.keys()
    for key, ref in independent.items():
        for field,value in repository[key].items():
            assert int(value)==int(ref[field]),(key,field,value,ref[field])
        assert ref["tie_sensitive"]==0
    assert sum(row["faults"] for key,row in independent.items() if key[-1]==0)==158243
    for d,w,first,sequence,any_one in ((5,2,10,10,50),(7,3,126,245,294)):
        target = independent[(d,w,0)]
        assert (target["single"],target["endpoint_lex_sequential"],target["any_single"]) == (first,sequence,any_one)
    assert independent[(7,3,0)]["sequential"] == 308
    assert independent[(7,3,0)]["marked_single"] == 392
    assert all(row["single"]==row["sequential"]==row["any_single"]==0
               for key,row in independent.items() if key[-1]==1)
    with (root/"leading_d7.csv").open(encoding="utf-8",newline="") as stream:
        leading = keyed(csv.DictReader(stream))
    assert [int(leading[(7,4,r)]["single"]) for r in (1,2)] == [1470,490]
    assert all(int(row["physical_faults"])==3612280 for row in leading.values())
    alternate = keyed(json.loads((root/"independent_leading.json").read_text(encoding="utf-8")))
    for key,row in leading.items():
        for field in ("single","simultaneous","sequential","any_single","marked_single"):
            assert int(row[field]) == alternate[key][field],(key,field)
        assert alternate[key]["tie_sensitive"] == 0
    print("Independent matcher agrees with every repository census row and the supplied counts.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("replay",type=Path,nargs="?")
    args = parser.parse_args()
    audit(args.archive)
    if args.replay:
        audit(args.replay)
        for file in FILES:
            assert (args.archive/file).read_bytes()==(args.replay/file).read_bytes(),file
            print("Reproduced",file)


if __name__ == "__main__":
    main()
