#!/usr/bin/env python3
"""Generate synthetic inputs and run the same CLI used for hardware data."""
import argparse
import math
from pathlib import Path
import subprocess
import sys

from motionfoot import CHANNELS, RAW, PLATEAUS, ROOT, write_csv


def sensor_adc(channel, force, cycle=0, unload=False):
    response = 30 + channel * 7 + 4000 * force / (force + 135 + channel * 3)
    response += math.sin(force / 180 * math.pi) * (cycle * 5 + (12 if unload else 0))
    return round(response)


def frame(index, adc):
    return dict(zip(RAW, (index, 1_000_000 + index * 10_000, 1600, *adc)))


def bench_files(directory):
    windows, samples = [], []
    for channel_index, channel in enumerate(CHANNELS):
        for cycle in range(3):
            steps = [("load",f) for f in (0, 40, 80, 120, 160)]
            steps += [("unload",f) for f in (120, 80, 40, 0)]
            if cycle == 2:
                steps.append(("hold",80))
            for branch, force in steps:
                t0 = len(samples) / 100
                duration = 30 if branch == "hold" else 1
                windows.append(dict(channel=channel,cycle=cycle,branch=branch,force_n=force,
                                    start_s=t0+.1,end_s=t0+duration-.1))
                adc = sensor_adc(channel_index, force, cycle, branch == "unload")
                for i in range(100*duration):
                    values = [sensor_adc(j,0) for j in range(8)]
                    drift = round(9 * i/(100*duration)) if branch == "hold" else 0
                    values[channel_index] = adc + (i%7-3) + drift
                    samples.append(frame(len(samples),values))
    write_csv(directory/"bench_raw.csv",RAW,samples)
    write_csv(directory/"plateaus_windows.csv",PLATEAUS,windows)


def session_files(directory):
    samples = []
    for index in range(1401):
        if index in (634,635):
            continue
        t = index/100
        if t < 4:
            left_total,right_total = 285,285
        elif t < 8:
            left_total,right_total = 330,220
        elif t < 11:
            left_total,right_total = 224,336
        else:
            left_total,right_total = 285,285
        excursion = 0 if t < 11 else 0.19 * math.sin((t-11)*math.pi/3)**2
        shares = [0.45-excursion,0.22+0.41*excursion,0.19+0.41*excursion,0.14+0.18*excursion]
        forces = [total * share for total in (left_total,right_total) for share in shares]
        adc = [sensor_adc(j,force) for j,force in enumerate(forces)]
        # Over-range synthetic heel sample. Preserve raw; derived left share must be blank.
        if index == 730:
            adc[0] = 4095
        samples.append(frame(index,adc))
    write_csv(directory/"session_raw.csv",RAW,samples)
    reference = [dict(start_s=a,end_s=b,left_kg=l,right_kg=r) for a,b,l,r in
                 [(2,3,37.5,37.5),(5,6,45,30),(9,10,30,45)]]
    write_csv(directory/"reference.csv",("start_s","end_s","left_kg","right_kg"),reference)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory")
    directory = Path(parser.parse_args().directory).resolve()
    directory.mkdir(parents=True,exist_ok=True)
    bench_files(directory)
    session_files(directory)

    def cli(*args, report=None):
        result = subprocess.run([sys.executable,str(ROOT/"tools"/"motionfoot.py"),*map(str,args)],
                                cwd=directory, check=True, text=True, capture_output=True)
        if report is not None:
            (directory/report).write_text(result.stdout,encoding="utf-8")
        else:
            print(result.stdout.strip())

    cli("summarize","bench_raw.csv","plateaus_windows.csv","plateaus.csv")
    cli("fit","plateaus.csv","calibration.json","--source","synthetic","--fixture","in-memory synthetic model",
        report="bench_report.json")
    cli("analyze","session_raw.csv","calibration.json",ROOT/"examples"/"layout.json","metrics.csv")
    cli("quality","session_raw.csv",report="capture_quality.json")
    cli("metrics-quality","metrics.csv",report="metrics_quality.json")
    cli("compare","metrics.csv","reference.csv",report="reference_report.json")
    cli("events","metrics.csv","events.csv","--baseline",2)
    cli("report","metrics.csv",ROOT/"tools"/"phases_template.csv","training_report.csv")
    cli("sync",ROOT/"tools"/"anchors_template.csv",
        "--check",ROOT/"tools"/"anchors_check_template.csv",report="sync_report.json")


if __name__ == "__main__":
    main()
