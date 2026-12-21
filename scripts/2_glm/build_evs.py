#!/usr/bin/env python3
"""build_evs.py <events.tsv> <outdir>

Builds FSL 3-column EV timing files (onset, duration, weight=1) from a
task-hands events.tsv. Per the paradigm structure discovery (each trial
has 4 phases: Fixation+/Picture/Blank/Rate, all tagged with the trial's
condition): models ONLY the Picture-viewing phase as the event of
interest (that's the actual pain/no-pain stimulus), split by condition,
plus a nuisance regressor for the Rate phase (unpleasantness-rating
screen -- a distinct cognitive process, response-locked duration) so its
variance doesn't contaminate the Pain>No_Pain contrast.

Outputs: <outdir>/Pain.txt, <outdir>/NoPain.txt, <outdir>/Rating.txt
"""
import csv
import sys
import os
import statistics

events_tsv, outdir = sys.argv[1], sys.argv[2]
os.makedirs(outdir, exist_ok=True)

rows = list(csv.DictReader(open(events_tsv), delimiter="\t"))

pic = [r for r in rows if r["event_type"] == "Picture"]
rate = [r for r in rows if r["event_type"] == "Rate"]

pain_pic = [r for r in pic if r["condition"] == "Pain"]
nopain_pic = [r for r in pic if r["condition"] == "No_Pain"]

# Fallback for any missing response_time (use the median of the valid ones
# for this run, rather than dropping the trial -- keeps EV row counts
# sane and avoids a silently-shortened design for a rare missed response).
valid_rt = [float(r["response_time"]) for r in rate if r["response_time"] != "n/a"]
median_rt = statistics.median(valid_rt) if valid_rt else 2.0


def write_ev(path, trial_rows, duration_fn):
    with open(path, "w") as f:
        for r in trial_rows:
            onset = float(r["onset"])
            duration = duration_fn(r)
            f.write(f"{onset:.3f}\t{duration:.3f}\t1\n")


write_ev(os.path.join(outdir, "Pain.txt"), pain_pic, lambda r: float(r["duration"]))
write_ev(os.path.join(outdir, "NoPain.txt"), nopain_pic, lambda r: float(r["duration"]))
write_ev(
    os.path.join(outdir, "Rating.txt"),
    rate,
    lambda r: float(r["response_time"]) if r["response_time"] != "n/a" else median_rt,
)

print(f"Pain: {len(pain_pic)} trials, NoPain: {len(nopain_pic)} trials, Rating: {len(rate)} trials")
