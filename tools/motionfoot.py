#!/usr/bin/env python3
"""Capture, calibrate and inspect MotionFoot prototype sessions."""
import argparse
from bisect import bisect_left, bisect_right
from collections import defaultdict, deque
from contextlib import contextmanager
import errno
import csv
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import math
import os
from pathlib import Path
from select import select
from statistics import fmean, median
import sys
from threading import Lock, Thread
import time

SITES = ("heel", "m1", "m5", "hallux")
CHANNELS = tuple(f"{side}_{site}" for side in ("L", "R") for site in SITES)
LOCAL_FORCE_FIELDS = tuple(f"{name}_n" for name in CHANNELS)
RAW = ("seq", "t_us", "scan_us", *CHANNELS)
METRICS = ("t_s", "seq", "quality", "missing_before", "left_share_pct",
           "L_front_pct", "R_front_pct", "L_x_mm", "L_y_mm", "R_x_mm", "R_y_mm",
           "L_sum_n", "R_sum_n", *LOCAL_FORCE_FIELDS)
PLATEAUS = ("channel", "cycle", "branch", "force_n", "start_s", "end_s")
ROOT = Path(__file__).resolve().parents[1]
APP = ROOT / "app" / "MotionFoot.html"


def records(path, fields):
    with open(path, newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        missing = set(fields) - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path} 缺少列 {', '.join(sorted(missing))}")
        yield from reader


def write_csv(path, fields, rows):
    with open(path, "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fields)
        writer.writeheader()
        writer.writerows(rows)


def number(value):
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"无效数字 {value}")
    return result


def percentile(values, p):
    ordered = sorted(values)
    return ordered[max(0, math.ceil(p * len(ordered)) - 1)] if ordered else None


def print_json(data):
    print(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False))


def save_json(path, data):
    Path(path).write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
                          encoding="utf-8")


def raw_rows(path):
    for row in records(path, RAW):
        yield parse_frame("F1," + ",".join(row[key] for key in RAW))


def parse_frame(line):
    fields = line.strip().split(",")
    if len(fields) != len(RAW) + 1 or fields[0] != "F1":
        raise ValueError("无效的 F1 数据帧")
    values = [int(value) for value in fields[1:]]
    if min(values) < 0 or values[0] >= 2**32 or max(values[3:]) > 4095:
        raise ValueError("F1 数值越界")
    return dict(zip(RAW, values))


class Clock:
    def __init__(self):
        self.first = None
        self.previous = None

    def accept(self, row):
        if self.first is None:
            self.first = row["t_us"]
        gap = 0
        if self.previous is not None:
            if row["t_us"] <= self.previous["t_us"]:
                raise ValueError("时间戳回退或重复。若设备重启，请开启新会话。")
            gap = (row["seq"] - self.previous["seq"]) % 2**32 - 1
            if gap < 0 or gap > 1_000_000:
                raise ValueError("帧序号回退或重复。若设备重启，请开启新会话。")
        self.previous = row
        return (row["t_us"] - self.first) / 1e6, gap


def linear_map(points, adc):
    xs = [point[0] for point in points]
    if adc <= xs[0]:
        return 0.0
    if adc > xs[-1] or adc >= 4090:
        return None
    index = bisect_left(xs, adc)
    x0, y0 = points[index - 1]
    x1, y1 = points[index]
    return y0 + (adc - x0) * (y1 - y0) / (x1 - x0)


def fit_curve(rows, adc_column="adc"):
    bins = defaultdict(list)
    for row in rows:
        bins[row["force_n"]].append(row[adc_column])
    if len(bins) < 4 or 0 not in bins:
        raise ValueError("需要零点和至少三个非零载荷等级")
    points = [[median(values), force] for force, values in sorted(bins.items())]
    if points[-1][0] >= 4090:
        raise ValueError("最高载荷进入 ADC 上轨")
    for (a, _), (b, _) in zip(points, points[1:]):
        if b - a < 10:
            raise ValueError("相邻校准点差小于 10 ADC counts。检查分压、贴合和量程。")
    return points


def cmd_summarize(args):
    samples = []
    clock = Clock()
    for row in raw_rows(args.raw):
        t_s, _ = clock.accept(row)
        samples.append((t_s, row))
    times = [sample[0] for sample in samples]
    plateaus = []
    for row in records(args.windows, PLATEAUS):
        channel = row["channel"]
        start, end = number(row["start_s"]), number(row["end_s"])
        force = number(row["force_n"])
        if (channel not in CHANNELS or not row["cycle"].strip() or
                row["branch"] not in ("load", "unload", "hold") or
                start < 0 or end <= start or force < 0):
            raise ValueError(f"标定窗口无效 {row}")
        segment = samples[bisect_left(times, start):bisect_right(times, end)]
        trace = [sample[channel] for _, sample in segment]
        if len(trace) < 20 or len(trace) / ((end - start) * 100) < 0.9:
            raise ValueError(f"标定窗口 {channel} {start}–{end}s 缺少足够样本")
        if max(trace) >= 4090:
            raise ValueError(f"标定窗口 {channel} {start}–{end}s 存在 ADC 上轨")
        plateaus.append({"channel": channel, "cycle": row["cycle"], "branch": row["branch"],
                         "force_n": force, "adc": median(trace), "n": len(trace),
                         "adc_p05": percentile(trace, .05), "adc_p95": percentile(trace, .95),
                         "adc_first": median(trace[:max(10, len(trace) // 10)]),
                         "adc_last": median(trace[-max(10, len(trace) // 10):])})
    if not plateaus:
        raise ValueError("缺少标定窗口")
    fields = ("channel", "cycle", "branch", "force_n", "adc", "n",
              "adc_p05", "adc_p95", "adc_first", "adc_last")
    write_csv(args.out, fields, plateaus)
    print(f"已汇总 {len(plateaus)} 个窗口。")


def cmd_fit(args):
    bench = defaultdict(list)
    fields = ("channel", "cycle", "branch", "force_n", "adc", "adc_first", "adc_last")
    for row in records(args.plateaus, fields):
        if (row["channel"] not in CHANNELS or not row["cycle"].strip()
                or row["branch"] not in ("load", "unload", "hold")):
            raise ValueError(f"无效标定记录 {row}")
        for col in ("force_n", "adc", "adc_first", "adc_last"):
            row[col] = number(row[col])
        if row["force_n"] < 0 or any(not 0 <= row[col] < 4090
                                    for col in ("adc", "adc_first", "adc_last")):
            raise ValueError(f"无效的标定力或 ADC {row}")
        bench[row["channel"]].append(row)

    curves, results = {}, {}
    for channel, rows in bench.items():
        ramps = [row for row in rows if row["branch"] != "hold"]
        cycles = sorted({row["cycle"] for row in ramps})
        curve = fit_curve(ramps)
        curves[channel] = curve
        full_scale = curve[-1][1]
        grouped = defaultdict(list)
        for row in ramps:
            grouped[(row["force_n"], row["branch"])].append(row["adc"])
        forces = sorted({row["force_n"] for row in ramps})
        paired = [abs(median(grouped[(f, "load")]) - median(grouped[(f, "unload")]))
                  for f in forces if 0 < f < full_scale
                  and (f, "load") in grouped and (f, "unload") in grouped]
        repeat = [max(values) - min(values) for (f, _), values in grouped.items()
                  if 0 < f < full_scale and len(values) >= 2]
        errors, out_of_range, unavailable = [], 0, 0
        for cycle in cycles:
            try:
                other = fit_curve([row for row in ramps if row["cycle"] != cycle])
            except ValueError:
                unavailable += 1
                continue
            for row in ramps:
                if row["cycle"] != cycle:
                    continue
                # Score interior levels; assess upper-range headroom in a separate test.
                if not 0 < row["force_n"] < full_scale:
                    continue
                predicted = linear_map(other, row["adc"])
                if predicted is None:
                    out_of_range += 1
                else:
                    errors.append(abs(predicted - row["force_n"]))
        holds = [abs(row["adc_last"] - row["adc_first"]) for row in rows
                 if row["branch"] == "hold"]
        span = curve[-1][0] - curve[0][0]
        results[channel] = {
            "cycles": len(cycles),
            "max_n": full_scale,
            "hysteresis_pct_adc_span": 100 * max(paired) / span if paired else None,
            "repeatability_pct_adc_span": 100 * max(repeat) / span if repeat else None,
            "hold_drift_pct_adc_span": 100 * max(holds) / span if holds else None,
            "held_out_interior_n": len(errors),
            "held_out_mae_n": fmean(errors) if errors else None,
            "held_out_out_of_range": out_of_range,
            "held_out_cycles_unavailable": unavailable,
        }
    if not curves:
        raise ValueError("缺少可标定通道")
    save_json(args.out, {"schema": 1, "source": args.source, "fixture": args.fixture,
                         "curves": curves, "bench_report": results})
    print_json(results)


class Analyzer:
    def __init__(self, calibration, layout):
        cal = json.loads(Path(calibration).read_text(encoding="utf-8"))
        geometry = json.loads(Path(layout).read_text(encoding="utf-8"))
        if cal.get("schema") != 1 or cal.get("source") not in ("synthetic", "bench"):
            raise ValueError("不支持的标定文件")
        self.source = cal["source"]
        self.curves = cal["curves"]
        for name, points in self.curves.items():
            if (name not in CHANNELS or len(points) < 4 or points[0][1] != 0
                    or not 0 <= number(points[0][0]) < number(points[-1][0]) < 4090
                    or any(number(a[0]) >= number(b[0]) or number(a[1]) >= number(b[1])
                           for a, b in zip(points, points[1:]))):
                raise ValueError(f"{name} 标定曲线无效")
        self.geometry = {item["name"]: (number(item["x_mm"]), number(item["y_mm"]))
                         for item in geometry["channels"]}
        if set(self.geometry) != set(CHANNELS):
            raise ValueError("鞋垫坐标必须覆盖所有八路")
        self.min_foot = number(geometry["min_foot_n"])
        if self.min_foot <= 0:
            raise ValueError("最小足部力必须大于零")
        self.clock = Clock()

    def frame(self, raw):
        t_s, gap = self.clock.accept(raw)
        flags = set()
        if gap:
            flags.add("gap")
        if raw["scan_us"] > 3000:
            flags.add("slow_scan")
        force = {}
        for name in CHANNELS:
            if raw[name] >= 4090:
                flags.add("adc_rail")
            if name in self.curves:
                force[name] = linear_map(self.curves[name], raw[name])
                if force[name] is None:
                    flags.add("out_of_cal")
            else:
                force[name] = None
                flags.add("uncalibrated")
        result = dict.fromkeys(METRICS)
        result.update(t_s=round(t_s, 6), seq=raw["seq"], missing_before=gap)
        for name, value in force.items():
            result[f"{name}_n"] = round(value, 3) if value is not None else None
        for side in ("L", "R"):
            names = [f"{side}_{site}" for site in SITES]
            if any(force[name] is None for name in names):
                continue
            total = sum(force[name] for name in names)
            result[f"{side}_sum_n"] = round(total, 3)
            if total < self.min_foot:
                flags.add("low_contact")
                continue
            result[f"{side}_front_pct"] = round(100 * sum(force[n] for n in names[1:]) / total, 2)
            for axis, index in (("x", 0), ("y", 1)):
                result[f"{side}_{axis}_mm"] = round(
                    sum(force[n] * self.geometry[n][index] for n in names) / total, 2)
        left, right = result["L_sum_n"], result["R_sum_n"]
        # One foot can be unloaded; require all channels and enough combined contact.
        if left is not None and right is not None and left + right >= self.min_foot:
            result["left_share_pct"] = round(100 * left / (left + right), 2)
        if "slow_scan" in flags:
            for field in METRICS[4:]:
                if field not in LOCAL_FORCE_FIELDS:
                    result[field] = None
        result["quality"] = "|".join(sorted(flags)) if flags else "ok"
        return result


def cmd_analyze(args):
    analyzer = Analyzer(args.cal, args.layout)
    write_csv(args.out, METRICS, (analyzer.frame(raw) for raw in raw_rows(args.raw)))
    print(f"输出 {args.out}，标定来源 {analyzer.source}。")


def cmd_quality(args):
    clock = Clock()
    periods, scans = [], []
    gap_count, count, rails = 0, 0, [0] * len(CHANNELS)
    previous = None
    for row in raw_rows(args.raw):
        _, gap = clock.accept(row)
        scans.append(row["scan_us"])
        if previous is not None and not gap:
            periods.append(row["t_us"] - previous)
        previous = row["t_us"]
        gap_count += gap
        count += 1
        rails = [n + (row[channel] >= 4090) for n, channel in zip(rails, CHANNELS)]
    if count < 2:
        raise ValueError("至少需要两帧做质量检查")
    print_json({"frames": count, "missing": gap_count,
                "missing_pct": 100 * gap_count / (count + gap_count),
                "nominal_measured_hz": round(1e6 / median(periods), 3) if periods else None,
                "p95_period_jitter_us": percentile([abs(p - 10000) for p in periods], .95),
                "p99_scan_us": percentile(scans, .99),
                "adc_rail_pct": {channel: 100 * n / count for n, channel in zip(rails, CHANNELS)}})


def cmd_metrics_quality(args):
    count = 0
    missing = 0
    blank = dict.fromkeys(LOCAL_FORCE_FIELDS, 0)
    flags = defaultdict(int)
    ratios = 0
    previous = None
    for frame in records(args.metrics, METRICS):
        t_s = number(frame["t_s"])
        if previous is not None and t_s <= previous:
            raise ValueError("分析帧时间戳回退或重复")
        previous = t_s
        if ((args.start is not None and t_s < args.start) or
                (args.end is not None and t_s > args.end)):
            continue
        count += 1
        missing += int(frame["missing_before"])
        for field in blank:
            blank[field] += not frame[field]
        for flag in frame["quality"].split("|"):
            flags[flag] += 1
        ratios += bool(frame["left_share_pct"])
    if not count:
        raise ValueError("范围内没有分析数据")
    print_json({"recorded_frames": count, "missing_before_frames": missing,
                "left_share_present_pct": 100 * ratios / count,
                "blank_force_pct": {name: 100 * n / count for name, n in blank.items()},
                "quality_counts": dict(flags)})


def cmd_compare(args):
    frames = list(records(args.metrics, ("t_s", "left_share_pct")))
    times = [number(frame["t_s"]) for frame in frames]
    if times != sorted(set(times)):
        raise ValueError("分析结果必须按时间递增且时间唯一")
    output = []
    for row in records(args.reference, ("start_s", "end_s", "left_kg", "right_kg")):
        start, end, left, right = (number(row[key]) for key in
                                  ("start_s", "end_s", "left_kg", "right_kg"))
        if start < 0 or end - start < 0.5 or min(left, right) < 0 or left + right <= 0:
            raise ValueError(f"无效参考区间 {row}")
        target = 100 * left / (left + right)
        window = frames[bisect_left(times, start):bisect_right(times, end)]
        measured = [number(f["left_share_pct"]) for f in window if f["left_share_pct"]]
        valid_pct = min(100.0, 100 * len(measured) / (100 * (end - start)))
        estimate = median(measured) if valid_pct >= 90 else None
        output.append({"start_s": start, "end_s": end, "reference_left_pct": round(target, 3),
                       "motionfoot_left_pct": estimate, "valid_pct": round(valid_pct, 2),
                       "error_pp": round(estimate - target, 3) if estimate is not None else None})
    if not output:
        raise ValueError("参考文件中没有静态参考区间")
    errors = [abs(row["error_pp"]) for row in output if row["error_pp"] is not None]
    print_json({"valid_windows": len(errors), "windows": len(output),
                "mae_pp": round(fmean(errors), 3) if errors else None,
                "p90_abs_error_pp": percentile(errors, .9), "trials": output})


def cmd_report(args):
    metrics = ("left_share_pct", "L_front_pct", "R_front_pct", "L_y_mm", "R_y_mm")
    frames = list(records(args.metrics, ("t_s", *metrics)))
    times = [number(frame["t_s"]) for frame in frames]
    if times != sorted(set(times)):
        raise ValueError("分析结果必须按时间递增且时间唯一")
    windows = ("rep", "phase", "start_s", "end_s")
    output_columns = {field: field + "_median" for field in metrics}
    report = []
    for row in records(args.phases, windows):
        start, end = number(row["start_s"]), number(row["end_s"])
        if not row["rep"].strip() or not row["phase"].strip() or start < 0 or end <= start:
            raise ValueError(f"无效动作阶段 {row}")
        selected = frames[bisect_left(times, start):bisect_left(times, end)]
        valid = sum(bool(f["left_share_pct"]) for f in selected)
        expected = max(1, round(100 * (end - start)))
        result = {key: row[key] for key in windows}
        result["left_share_valid_pct"] = round(100 * min(1, valid / expected), 2)
        for field, output in output_columns.items():
            values = [number(frame[field]) for frame in selected if frame[field]]
            result[output] = round(median(values), 2) if len(values) >= expected * .9 else None
        report.append(result)
    if not report:
        raise ValueError("缺少已标注的动作阶段")
    write_csv(args.out, (*windows, "left_share_valid_pct", *output_columns.values()), report)
    print(f"输出 {len(report)} 个动作阶段到 {args.out}。")


def cmd_sync(args):
    anchors = [(number(row["left_us"]), number(row["right_us"]))
               for row in records(args.anchors, ("left_us", "right_us"))]
    if len(anchors) < 3 or any(b[0] <= a[0] or b[1] <= a[1]
                               for a, b in zip(anchors, anchors[1:])):
        raise ValueError("需要至少三个按时间递增、跨会话分布的同步锚点")
    x0 = fmean(x for x, _ in anchors)
    y0 = fmean(y for _, y in anchors)
    scale = sum((x - x0) * (y - y0) for x, y in anchors) / sum(
        (y - y0) ** 2 for _, y in anchors)
    offset = x0 - scale * y0
    residuals = [abs(x - (scale * y + offset)) / 1000 for x, y in anchors]
    report = {"mapping": "left_us = right_us * scale + offset_us", "scale": scale,
              "offset_us": offset, "drift_correction_ppm": (scale - 1) * 1e6,
              "training_p95_residual_ms": percentile(residuals, .95),
              "training_max_residual_ms": max(residuals)}
    if args.check:
        check = [abs(number(row["left_us"]) - (scale * number(row["right_us"]) + offset)) / 1000
                 for row in records(args.check, ("left_us", "right_us"))]
        report.update(check_anchors=len(check), check_p95_residual_ms=percentile(check, .95),
                      check_max_residual_ms=max(check) if check else None)
    if args.out:
        save_json(args.out, report)
    print_json(report)


def app_server(port, samples, lock, source):
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *_):
            pass

        def do_GET(self):
            if self.path == "/":
                payload, mime = APP.read_bytes(), "text/html; charset=utf-8"
            elif self.path == "/live":
                with lock:
                    fresh = bool(samples and time.monotonic() - samples[-1][0] < 1)
                    payload = json.dumps({"source": source, "fresh": fresh,
                                          "rows": [row for _, row in samples]}).encode()
                mime = "application/json"
            else:
                self.send_error(404)
                return
            self.send_response(200)
            self.send_header("Content-Type", mime)
            self.send_header("Content-Length", str(len(payload)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(payload)

    return ThreadingHTTPServer(("127.0.0.1", port), Handler)


@contextmanager
def open_serial(port):
    try:
        import fcntl
        import struct
        import termios
        import tty
    except ImportError:
        raise ValueError("USB 采集支持 macOS 或 Linux") from None
    fd = os.open(port, os.O_RDWR | os.O_NOCTTY | os.O_NONBLOCK)
    try:
        tty.setraw(fd)
        config = termios.tcgetattr(fd)
        config[2] |= termios.CLOCAL | termios.CREAD
        config[4] = config[5] = termios.B115200
        termios.tcsetattr(fd, termios.TCSANOW, config)
        try:
            fcntl.ioctl(fd, termios.TIOCMBIS, struct.pack("i", termios.TIOCM_DTR))
        except OSError as error:
            if error.errno != errno.ENOTTY:
                raise
        yield fd
    finally:
        os.close(fd)


def cmd_capture(args):
    if args.seconds is not None and (not math.isfinite(args.seconds) or args.seconds <= 0):
        raise ValueError("采集时长必须为正数")
    if args.live is not None and not 1 <= args.live <= 65535:
        raise ValueError("实时页面端口必须为 1 至 65535")
    if bool(args.cal) != bool(args.layout) or (args.live and not args.cal):
        raise ValueError("实时分析需要同时提供 --cal 和 --layout")
    analyzer = Analyzer(args.cal, args.layout) if args.cal else None
    if analyzer and analyzer.source != "bench":
        raise ValueError("实机采集须配合实机标定。未标定时请先采原始数据。")
    clock, latest, lock = Clock(), deque(maxlen=150), Lock()
    count = rejected = 0
    server = None
    try:
        if args.live:
            server = app_server(args.live, latest, lock, analyzer.source)
            Thread(target=server.serve_forever, daemon=True).start()
            print(f"实时页面 http://127.0.0.1:{server.server_port}/", flush=True)
        with open_serial(args.port) as board, \
                open(args.out, "x", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, RAW)
            writer.writeheader()
            start = time.monotonic()
            buffer = bytearray()
            while args.seconds is None or time.monotonic() - start < args.seconds:
                if not select([board], [], [], 0.25)[0]:
                    continue
                try:
                    chunk = os.read(board, 65536)
                except BlockingIOError:
                    continue
                if not chunk:
                    raise ValueError("串口已断开")
                buffer.extend(chunk)
                lines = buffer.split(b"\n")
                buffer = bytearray(lines.pop())
                if len(buffer) > 1024:
                    buffer.clear()
                    rejected += 1
                for line in lines:
                    try:
                        raw = parse_frame(line.decode("ascii"))
                    except ValueError:
                        rejected += 1
                        continue
                    if analyzer:
                        frame = analyzer.frame(raw)
                    else:
                        clock.accept(raw)
                    writer.writerow(raw)
                    count += 1
                    if count % 100 == 0:
                        stream.flush()
                    if server and count % 4 == 1:
                        with lock:
                            latest.append((time.monotonic(), frame))
    except KeyboardInterrupt:
        pass
    finally:
        if server:
            server.shutdown()
            server.server_close()
    print(f"记录 {count} 帧，拒绝 {rejected} 行。")
    if count == 0:
        raise ValueError("本次无数据，请检查串口和固件")


def cmd_events(args):
    # AP signal excursions are candidates. Match against video before using this as a rep counter.
    if not 0 < args.low < args.high or args.baseline < 0.5:
        raise ValueError("要求 0 < low < high，且静站基线至少 0.5 秒")
    rows = []
    for record in records(args.metrics, ("t_s", "L_front_pct", "R_front_pct", "quality")):
        has_contact = record["L_front_pct"] and record["R_front_pct"]
        good = has_contact and record["quality"] == "ok"
        rows.append((number(record["t_s"]), fmean((number(record["L_front_pct"]),
                    number(record["R_front_pct"]))) if good else None))
    baseline = [value for t_s, value in rows if t_s <= args.baseline and value is not None]
    if len(baseline) < 40:
        raise ValueError("可用静站基线不足")
    center = median(baseline)
    smooth = deque(maxlen=15)
    candidates = []
    start, peak_t, peak = None, None, 0.0
    for t_s, value in rows:
        if t_s <= args.baseline:
            continue
        if value is None:
            smooth.clear()
            start, peak_t, peak = None, None, 0.0
            continue
        smooth.append(value)
        offset = abs(fmean(smooth) - center)
        if start is None and len(smooth) == smooth.maxlen and offset >= args.high:
            start, peak_t, peak = t_s, t_s, offset
        elif start is not None:
            if offset > peak:
                peak_t, peak = t_s, offset
            if offset <= args.low:
                if 0.4 <= t_s - start <= 8:
                    candidates.append({"start_s": start, "peak_s": peak_t, "end_s": t_s,
                                       "ap_excursion_pp": round(peak, 2)})
                start, peak_t, peak = None, None, 0.0
    write_csv(args.out, ("start_s", "peak_s", "end_s", "ap_excursion_pp"), candidates)
    print(f"找到 {len(candidates)} 个前后足变化候选事件。")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(required=True)
    commands = (
        ("capture", cmd_capture, ("port", "out")),
        ("summarize", cmd_summarize, ("raw", "windows", "out")),
        ("fit", cmd_fit, ("plateaus", "out")),
        ("analyze", cmd_analyze, ("raw", "cal", "layout", "out")),
        ("quality", cmd_quality, ("raw",)),
        ("metrics-quality", cmd_metrics_quality, ("metrics",)),
        ("compare", cmd_compare, ("metrics", "reference")),
        ("report", cmd_report, ("metrics", "phases", "out")),
        ("sync", cmd_sync, ("anchors",)),
        ("events", cmd_events, ("metrics", "out")),
    )
    for name, run, positionals in commands:
        command = sub.add_parser(name)
        command.set_defaults(run=run)
        for key in positionals:
            command.add_argument(key)
        if name == "capture":
            command.add_argument("--seconds", type=float)
            command.add_argument("--cal")
            command.add_argument("--layout")
            command.add_argument("--live", type=int, metavar="PORT")
        if name == "metrics-quality":
            command.add_argument("--start", type=float)
            command.add_argument("--end", type=float)
        if name == "fit":
            command.add_argument("--source", choices=("bench", "synthetic"), required=True)
            command.add_argument("--fixture", required=True)
        if name == "sync":
            command.add_argument("--out")
            command.add_argument("--check")
        if name == "events":
            command.add_argument("--baseline", type=float, default=2.0)
            command.add_argument("--low", type=float, default=3.0)
            command.add_argument("--high", type=float, default=7.0)
    args = parser.parse_args()
    try:
        args.run(args)
    except (ValueError, OSError, KeyError, TypeError, UnicodeError) as error:
        parser.exit(1, f"MotionFoot: {error}\n")


if __name__ == "__main__":
    main()
