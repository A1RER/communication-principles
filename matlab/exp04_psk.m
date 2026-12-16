function result = exp04_psk(outDir)
%EXP04_PSK BPSK 通带波形、相干解调、升余弦成形及 Gray QPSK 性能。

%% 运行设置与采样参数
    % 可传入输出目录保存图 01～07、指标表和原始信号。
    if nargin < 1
        outDir = tempname(fileparts(fileparts(mfilename('fullpath'))));
    end
    labutil.ensure_dir(outDir);
    rng(20261125, 'twister');
    % 调参｜码元速率 Rs 决定矩形 BPSK 的零点间带宽 2*Rs。改 Rs 后，检查接收带通与低通的截止频率。
    Rs = 1000;       % 码元速率（Baud）
    % sps 取正偶数，本程序用 sps/2 定位码元中心。采样率 fs 随 Rs 和 sps 自动更新。
    sps = 64;        % 每个码元的采样点数
    fs = Rs * sps;   % 采样率（Hz）
    % 调参｜例如将 fc 改为 10000，图 05 的正频谱中心移到 10 kHz。带通上下限须在 (0, fs/2) 内。
    fc = 8000;       % 载频（Hz）

%% 1. 矩形基带与 BPSK 调制（图 01）
    % 比特 0、1 分别映射为 -1、+1。乘以载波后，两种符号的相位相差 π。
    bits = randi([0 1], 1, 2048);
    symbols = 2 * bits - 1;
    t = (0:numel(bits) * sps - 1) / fs;
    carrier = cos(2 * pi * fc * t);
    nrz = repelem(symbols, sps);
    tx = nrz .* carrier;

%% 2. BPSK 相干解调与抽样判决（图 02、03）
    % 矩形 BPSK 的第一零点在 fc ± Rs（7、9 kHz），零点间带宽为 2 kHz。
    % 本实验接收带通取 fc ± 1.5 kHz（6.5～9.5 kHz），低通截止频率为 1.3 kHz。
    % 两个滤波器均为 256 阶对称 FIR。卷积取中段，使输出与原信号在时间上对齐。
    % 调参｜方括号内是相对载频的偏移量（Hz）。若要求截止频率取矩形 BPSK 的第一零点，
    % 将 [-1500 1500] 改为 [-Rs Rs]。当前 Rs 下，截止频率即 7～9 kHz，总宽 2 kHz。
    bpf = fir1(256, (fc + [-1500 1500]) / (fs / 2), 'bandpass');
    % 调参｜1300 是低通截止频率（Hz）。例如改为 1000 后，对照图 02 最后一行与图 03 的抽样点。
    % fir1 首个参数 256 是阶数。试改阶数时可用偶数（如 128），便于保持码元中心对齐。
    lpf = fir1(256, 1300 / (fs / 2));

    % 图 02 从上到下依次显示接收信号、带通输出、相干乘法输出和低通输出。
    bandpass = conv(tx, bpf, 'same');
    mixed = 2 * bandpass .* carrier;
    baseband = conv(mixed, lpf, 'same');

    % 跳过首尾各 8 个码元，在其余码元的中心抽样；大于零判 1，否则判 0。
    valid = 9:numel(bits) - 8;
    centers = (valid - 1) * sps + sps / 2 + 1;
    bpskErrors = nnz((baseband(centers) > 0) ~= bits(valid));
    assert(bpskErrors == 0, '无噪声 BPSK 判决失败。');
    nodePlots({nrz, carrier, tx}, {'矩形基带', '载波', 'BPSK'}, ...
        t, fs, outDir, '01_bpsk_tx');
    nodePlots({tx, bandpass, mixed, baseband}, ...
        {'带通前', '带通后', '相干乘法器输出', '低通后'}, ...
        t, fs, outDir, '02_bpsk_rx');

    h = experimentFigure('相干解调前后', 2);
    plot(t * 1e3, nrz, '--', t * 1e3, baseband);
    hold on
    plot(t(centers) * 1e3, baseband(centers), 'o');
    xlim([16 28]);
    padWaveformAxis();
    grid on
    legend('原始 NRZ', '滤波后基带', '码元中心');
    xlabel('时间 / ms');
    ylabel('幅度');
    title(sprintf('无噪声 BPSK：%d 个稳态判决，%d 个错误', numel(valid), bpskErrors));
    labutil.savefig(h, outDir, '03_bpsk_decisions');

%% 3. 升余弦脉冲成形与发射谱比较（图 04、05）
    % 升余弦脉冲，u 为以符号周期为单位的时间；奇点取解析极限。
    % 调参｜alpha 为滚降系数。例如改为 0.25，当前 Rs 下图 05 的升余弦理论总带宽从 1500 降至 1250 Hz。
    alpha = 0.5;
    u = (-8 * sps:8 * sps) / sps;
    den = 1 - (2 * alpha * u) .^ 2;
    regular = abs(den) > 1e-12;
    pulse = zeros(size(u));
    pulse(regular) = sinc(u(regular)) .* cos(pi * alpha * u(regular)) ./ den(regular);
    pulse(~regular) = pi / 4 * sinc(1 / (2 * alpha));
    impulses = zeros(size(nrz));
    impulses(sps / 2 + 1:sps:end) = symbols;
    rc = conv(impulses, pulse, 'same');
    rcTx = rc .* carrier;
    assert(max(abs(rc(centers) - symbols(valid))) < 1e-10);
    nodePlots({rc, carrier, rcTx}, {'升余弦基带', '载波', '升余弦 BPSK'}, ...
        t, fs, outDir, '04_rc_tx');

    h = experimentFigure('发射功率谱密度比较', 2);
    [pn, f] = pwelch(tx, hann(4096), 2048, 8192, fs, 'onesided');
    [pr, ~] = pwelch(rcTx, hann(4096), 2048, 8192, fs, 'onesided');
    plot(f / 1000, 10 * log10(max(pn, eps)), f / 1000, 10 * log10(max(pr, eps)));
    hold on

    % 虚线标出升余弦理论边界 fc ± (1+α)Rs/2，点线标出矩形脉冲的第一零点。
    rcHalf = (1 + alpha) * Rs / 2;
    xline((fc - rcHalf) / 1000, '--');
    xline((fc + rcHalf) / 1000, '--');
    xline((fc - Rs) / 1000, ':');
    xline((fc + Rs) / 1000, ':');
    xlim([4 12]);
    ylim([-115 -25]);
    grid on
    xlabel('频率 / kHz');
    ylabel('PSD / (dB/Hz)');
    legend('矩形 NRZ', '升余弦', 'Location', 'south');
    title('相同消息序列：虚线为升余弦理论边界，点线为矩形第一零点');
    labutil.savefig(h, outDir, '05_pulse_spectra');

    % 在同一频带内累加两种信号的功率谱，再分别除以各自的总功率。
    inBand = abs(f - fc) <= rcHalf;
    powerFraction = [sum(pn(inBand)) / sum(pn);
                     sum(pr(inBand)) / sum(pr)];
    assert(powerFraction(2) > 0.99 && powerFraction(2) > powerFraction(1));
    % 若改了 alpha 或 Rs，下方列名 fraction_in_1500_Hz 中的 1500 也要按实际带宽 2*rcHalf 更新。
    bpskTable = table(["矩形 NRZ"; "升余弦"], [2 * Rs; 2 * rcHalf], powerFraction, ...
        'VariableNames', {'pulse', 'null_to_null_or_ideal_width_Hz', 'fraction_in_1500_Hz'});
    writetable(bpskTable, fullfile(outDir, 'bpsk_metrics.csv'));

%% 4. QPSK 星座图（图 06）
    % 图 06 按指导书采用每符号信噪比 Es/N0。图 07 的误码率横轴采用每比特信噪比 Eb/N0。
    % 调参｜Inf 表示无噪声，后三个数是 Es/N0（dB）。例如用 [Inf 0 3 6] 比较三档噪声；图 06 按 2×2 排列。
    constellationDb = [Inf 0 5 10];
    % 3000 是每幅星座图的符号数。增大后点云更密，每个符号仍由 I、Q 两个比特决定。
    qbits = randi([0 1], 2, 3000);
    ideal = ((2 * qbits(1, :) - 1) + 1i * (2 * qbits(2, :) - 1)) / sqrt(2);
    observations = cell(size(constellationDb));
    h = experimentFigure('QPSK 星座', 3);
    for k = 1:numel(constellationDb)
        % 星座归一化到 Es = 1，I、Q 噪声各占总噪声功率 N0 的一半。
        esN0 = 10^(constellationDb(k) / 10);
        noiseStd = sqrt(1 / (2 * esN0));
        r = ideal + noiseStd * (randn(size(ideal)) + 1i * randn(size(ideal)));
        observations{k} = r;
        subplot(2, 2, k);
        plot(real(r), imag(r), '.', 'MarkerSize', 3);
        hold on
        plot(real(unique(ideal)), imag(unique(ideal)), 'ko', 'MarkerSize', 7);
        xline(0);
        yline(0);
        axis equal
        axis([-2.5 2.5 -2.5 2.5]);
        grid on
        xlabel('同相 I');
        ylabel('正交 Q');
        if isinf(constellationDb(k))
            title('无噪声');
        else
            title(sprintf('E_s/N_0 = %g dB', constellationDb(k)));
        end
    end
    labutil.savefig(h, outDir, '06_qpsk_constellations');

%% 5. QPSK 误码率仿真与理论曲线（图 07，选做）
    % 每个信噪比下分块生成比特并累计错判数，最后与相干 Gray QPSK 理论值比较。
    % 调参｜图 07 默认每 1 dB 取一点。临时按 2 dB 演示可写为 (0:2:10)'；若改范围，可同步调整下方 xticks。
    ebn0dB = (0:10)';
    theory = erfc(sqrt(10 .^ (ebn0dB / 10))) / 2;
    % 调参｜每个信噪比仿真的总比特数，取正偶数。减少可加快演示，但高信噪比处可能测到零次误码。
    nBits = 12000000;
    % 每批处理的 QPSK 符号数。内存紧张时可减小此值，总比特数由 nBits 决定。
    blockSymbols = 100000;
    errors = zeros(size(ebn0dB));
    for k = 1:numel(ebn0dB)
        sigma = 1 / (2 * sqrt(10^(ebn0dB(k) / 10)));
        for first = 1:blockSymbols:nBits / 2
            count = min(blockSymbols, nBits / 2 - first + 1);
            b = randi([0 1], 2, count);
            % 每列为一个 QPSK 符号的 I、Q 坐标；两轴零门限判决。
            received = (2 * b - 1) / sqrt(2) + sigma * randn(2, count);
            errors(k) = errors(k) + nnz((received > 0) ~= b);
        end
    end
    ber = errors / nBits;
    assert(all(abs(errors - nBits * theory) < 6 * sqrt(nBits * theory .* (1 - theory))), ...
        'QPSK 误码计数偏离二项模型六个标准差。');
    berTable = table(ebn0dB, repmat(nBits, size(errors)), errors, ber, theory, ...
        'VariableNames', {'EbN0_dB', 'bits', 'errors', 'simulated_BER', 'theoretical_BER'});
    writetable(berTable, fullfile(outDir, 'qpsk_ber.csv'));
    h = experimentFigure('QPSK 误码率', 2);
    semilogy(ebn0dB, theory, '-', ebn0dB, ber, 'o', 'LineWidth', 1.4);
    grid on
    xlabel('E_b/N_0 / dB');
    ylabel('比特误码率');
    xticks(0:10);
    legend('理论', '蒙特卡洛', 'Location', 'southwest');
    title('相干 Gray QPSK，复高斯白噪声信道');
    labutil.savefig(h, outDir, '07_qpsk_ber');

%% 保存实验数据与判决结果
    result = struct('bpskErrors', bpskErrors, 'bpskDecisions', numel(valid), ...
        'bpsk', bpskTable, 'qpsk', berTable);
    save(fullfile(outDir, 'signals.mat'), 'fs', 'Rs', 'fc', 'bits', 'alpha', 'pulse', 'bpf', 'lpf', 't', ...
        'nrz', 'carrier', 'tx', 'bandpass', 'mixed', 'baseband', 'centers', 'rc', 'rcTx', ...
        'constellationDb', 'ideal', 'observations', 'result');
    disp(bpskTable);
    disp(berTable);
    fprintf('实验4通过。BPSK 错判 %d/%d。\n', bpskErrors, numel(valid));
end

function h = experimentFigure(name, rows)
    h = labutil.fig(name, rows);
    % 调参｜1.18 将本实验画布加高 18%，给每一行子图留出更多高度。
    h.Position(4) = round(h.Position(4) * 1.18);
end

function padWaveformAxis()
    % 调参｜0.05 表示在原有时域纵轴的上下两端各增加 5% 的量程。
    limits = ylim;
    margin = 0.05 * diff(limits);
    ylim([limits(1) - margin, limits(2) + margin]);
end

function nodePlots(nodes, names, t, fs, outDir, file)
    % 每行对应一个节点。三列依次为时域波形、双边幅度谱和单边功率谱。
    h = experimentFigure(file, numel(nodes));
    for k = 1:numel(nodes)
        x = nodes{k};
        row = (k - 1) * 3;

        subplot(numel(nodes), 3, row + 1);
        plot(t * 1000, x);
        xlim([16 24]);
        padWaveformAxis();
        grid on
        xlabel('时间 / ms');
        ylabel('幅度');
        title([names{k} ' · 时域']);

        subplot(numel(nodes), 3, row + 2);
        [f, a] = labutil.spectrum(x, fs);
        plot(f / 1000, a);
        xlim([-20 20]);
        grid on
        xlabel('频率 / kHz');
        ylabel('|FFT| / N');
        title('双边幅度谱');

        subplot(numel(nodes), 3, row + 3);
        [p, fp] = pwelch(x, hann(4096), 2048, 8192, fs, 'onesided');
        plot(fp / 1000, 10 * log10(max(p, eps)));
        xlim([0 20]);
        grid on
        xlabel('频率 / kHz');
        ylabel('PSD / (dB/Hz)');
        title('单边 Welch 功率谱密度');
    end
    labutil.savefig(h, outDir, file);
end
