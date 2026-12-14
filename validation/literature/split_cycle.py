#!/usr/bin/env python3
"""Convert a literal recorded cycle to a numeric author-comparator matrix.
No time fitting, rescaling, or synthetic endpoint insertion.
"""
import argparse
import csv
import pathlib

def split(src,dst,cycle):
    with src.open(newline="") as f:
        reader=csv.reader(f);header=next(reader)
        if len(set(header))!=len(header) or header[:3]!=["cycle","phase_s","t_s"]:
            raise ValueError("unrecognized/duplicate columns")
        rows=[row for row in reader if len(row)==len(header) and int(row[0])==cycle]
    if len(rows)<2 or float(rows[0][1])!=0 or any(float(b[1])<=float(a[1]) for a,b in zip(rows,rows[1:])):
        raise ValueError("cycle not fully sampled or not increasing")
    with dst.open("x",newline="") as f:
        writer=csv.writer(f);writer.writerow(header);writer.writerows(rows)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("source",type=pathlib.Path);p.add_argument("destination",type=pathlib.Path);p.add_argument("cycle",type=int)
    a=p.parse_args();split(a.source,a.destination,a.cycle)
