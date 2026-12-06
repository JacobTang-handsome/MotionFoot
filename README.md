# MotionFoot v0.1 · 双脚足底受力原型

首个验证场景是徒手深蹲。要回答的问题是，同一个人在蹲起的哪个阶段更偏向一侧，看到反馈后，下一组能否有意识地调整。站姿转移用来建立静态参考，硬拉和单腿动作在深蹲的测量与反馈验收通过后接入。

## 从这里开始

| 文件 | 用途 |
|---|---|
| `docs/MotionFoot_Prototype_Guide.md` | 传感器与阵列选型、接线、鞋垫叠层、采购与验收、市场对照、无线和 PCB 路线 |
| `docs/BOM.csv` | 分次采购表、候选料号、预算和替换条件 |
| `firmware/MotionFoot/MotionFoot.ino` | XIAO nRF52840 Sense 与 MCP3208 的 8 通道、100 Hz USB 采集固件 |
| `tools/motionfoot.py` | 串口记录、质量检查、标定、试验对照、事件候选与离线时钟拟合 |
| `app/MotionFoot.html` | 实时与回放页面，提供离散测点、足内 CoP 估计和双脚趋势 |
| `examples/` | 合成回放 CSV、脚型坐标样例 |
| `tools/*_template.csv` | 台架载荷时间窗、双秤对照、同步标记模板 |
| `docs/Validation_Log.csv` | 实测记录模板 |
| `docs/Software_Verification.md` | 本次验证和实机待办 |

直接打开 `app/MotionFoot.html` 可使用内置合成示例，也可导入 `examples/synthetic_metrics.csv`。外部 CSV 需是 `analyze` 的输出。

## macOS 采集与标定

在 Arduino IDE 选 **Seeed nRF52 Boards → Seeed XIAO nRF52840 Sense**，打开 `firmware/MotionFoot/MotionFoot.ino`，按手册接线后上传。命令均在项目根目录执行。电脑端仅需 Python 3.9 或以上，串口采集使用 macOS / Linux 自带接口。

```bash
ls /dev/cu.usbmodem*
```

把下列串口名换成上一条命令显示的设备。采集时关闭 Arduino IDE 的串口监视器。程序从首条有效帧定义会话 `t=0`，录制途中设备重启后需新建会话，输出 CSV 使用新文件名。

```bash
python3 tools/motionfoot.py capture /dev/cu.usbmodem1101 bench_raw.csv --seconds 180
python3 tools/motionfoot.py quality bench_raw.csv
```

根据台架载荷的时间段填写 `bench_windows.csv`，格式见 `tools/plateaus_template.csv`。表中 `force_n` 为参考牛顿值，供参考的质量换算为 `质量 kg × 9.80665`。按实际采集划定稳定区间。单点可先跑完整流程，所有测点完成标定后才生成双脚份额。

```bash
python3 tools/motionfoot.py summarize bench_raw.csv bench_windows.csv plateaus.csv
python3 tools/motionfoot.py fit plateaus.csv calibration.json --source bench --fixture 'shoe01-stackA'
```

复制并修改 `examples/layout.json`，用尺量取两只鞋垫各测点的实际毫米坐标。以左右鞋垫足跟中线作 x 轴原点，俯视图从左到右为 x 正方向，鞋跟端向鞋尖为 y 正方向。不同脚的坐标各自独立。换鞋、移动测点、更换元件或改变叠层/分压后重新标定对应装配。

```bash
python3 tools/motionfoot.py capture /dev/cu.usbmodem1101 session01_raw.csv \
  --cal calibration.json --layout layout.json --live 8765
python3 tools/motionfoot.py analyze session01_raw.csv calibration.json layout.json session01_metrics.csv
python3 tools/motionfoot.py metrics-quality session01_metrics.csv
python3 tools/motionfoot.py compare session01_metrics.csv reference.csv
python3 tools/motionfoot.py events session01_metrics.csv candidates.csv --baseline 2
python3 tools/motionfoot.py report session01_metrics.csv phases.csv session01_report.csv
```

实时采集时打开 [本地面板](http://127.0.0.1:8765/) 并点击“连接实时采集”。录制用 `Control+C` 停止。分析命令输出可回放 CSV。对照命令将每个参考窗口内的有效双脚份额中位数与双秤读数比较。候选事件命令使用静站前足比例基线，按越过阈值及回到基线识别受力变化，按视频标注计算精确率和召回率后再决定是否作为自动计次。用 `tools/phases_template.csv` 记录视频划分的动作阶段，`report` 输出各阶段的左右份额、前足份额和足内 CoP 前后位置的中位数。每项至少覆盖该阶段的 90% 帧才输出数值。

## 无硬件复现

```bash
python3 tools/make_demo.py demo_generated
open app/MotionFoot.html
```

生成的 `demo_generated/metrics.csv` 可导入面板。全流程用合成 ADC 作为输入，并注入丢帧和 ADC 上轨，便于检查异常帧的处理。
