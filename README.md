# 通信原理实验 · MATLAB

用四个可独立运行的实验观察调制、加噪和解调对信号的影响。每个实验都生成波形或频谱图、CSV 指标和原始信号，并通过数值检查对照理论结果。输入信号由代码生成，无需下载数据集。

## 快速运行

已在 MATLAB R2024b 和 Signal Processing Toolbox 环境下验证。将项目下载到可写目录，在 MATLAB 中把当前文件夹切换到项目根目录，然后执行

```matlab
cd matlab
resultDir = run_all()
```

[run_all.m](matlab/run_all.m) 会依次执行四项实验。第一次运行在项目根目录创建 `simulation/`。如果该目录已存在，程序会在同级新建一个随机命名的目录。每次都可通过 `resultDir` 找到本次结果。

图形在后台导出。运行结束后，可直接在 MATLAB 中查看 QPSK 误码率曲线和数据

```matlab
pskDir = fullfile(resultDir, 'experiment04');
open(fullfile(pskDir, '07_qpsk_ber.png'))
ber = readtable(fullfile(pskDir, 'qpsk_ber.csv'))
```

## 实验与输出

| 源码 | 观察重点 | 结果目录和指标文件 |
| --- | --- | --- |
| [一 · 线性调制](matlab/exp01_linear_modulation.m) | 对比 AM、DSB、SSB 的频谱，观察本振相位误差对 DSB 解调增益的影响 | `experiment01/` 下的 `phase_metrics.csv` |
| [二 · FM 发送机](matlab/exp02_fm_transmitter.m) | 改变调频指数，比较卡森带宽、频谱能量占比和带内信噪比 | `experiment02_fc250/` 下的 `bandwidth_metrics.csv`、`noise_metrics.csv` |
| [三 · FM 接收机](matlab/exp03_fm_receiver.m) | 对比差分整流和差分 Hilbert 包络鉴频在不同噪声水平下的恢复误差 | `experiment03/` 下的 `receiver_metrics.csv` |
| [四 · 相移键控](matlab/exp04_psk.m) | 对比矩形与升余弦成形的 BPSK 频谱，观察 Gray QPSK 星座和误码率 | `experiment04/` 下的 `bpsk_metrics.csv`、`qpsk_ber.csv` |

每个实验目录还包含 PNG 图和 `signals.mat`。默认参数下，完整运行共生成 20 张图、6 份 CSV、4 份 MAT 和一份总日志 `matlab_log.txt`。

## 只运行一项实验

在 `matlab/` 目录中调用对应函数即可。以 FM 接收机为例，下面的命令为本次运行生成新路径，并读取两种鉴频方法的结果。

```matlab
outDir = tempname(fileparts(pwd));
exp03_fm_receiver(outDir);
metrics = readtable(fullfile(outDir, 'receiver_metrics.csv'));
disp(metrics(:, {'beta','input_snr_dB','method','rmse'}))
```

单独运行时，指定已有目录会覆盖其中的同名结果文件。请保留 [labutil.m](matlab/labutil.m) 与其他五个源文件的相对位置，它提供绘图、滤波、噪声生成和指标计算函数。

## 如何核对结果

以下数值来自默认参数的一次完整运行。实验二至四使用固定随机种子。

- **线性调制**　把本振相差从 0° 增大到 60°，经滤波器通带增益校正后的 DSB 解调增益从 0.50 降至 0.25。相差达到 90° 时，增益接近零。
- **FM 发送机**　基带频率为 5 Hz，调频指数为 10 和 20 时，卡森带宽分别为 110 Hz 和 210 Hz。实验二、三的输入信噪比按卡森带内噪声功率计算，`fullband_snr_dB` 列记录全带宽结果。
- **FM 接收机**　载频为 250 Hz，调频指数为 20 时，带内信噪比从 10 dB 降至 0 dB，差分整流法的稳态均方根误差从约 0.040 增至 2.16。统计区间为第 1 秒至第 5 秒，不含右端点。
- **相移键控**　无噪声 BPSK 的 2,032 次判决全部正确。QPSK 星座图使用每符号信噪比 Es/N₀，误码率曲线使用每比特信噪比 Eb/N₀。每个误码率点仿真 1,200 万比特，6 dB 时实测误码率约为 0.00238，理论值约为 0.00239。

## 许可证

本项目采用 [MIT 许可证](LICENSE)。
