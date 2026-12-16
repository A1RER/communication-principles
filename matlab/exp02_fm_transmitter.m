function result = exp02_fm_transmitter(outDir, fc)
    %EXP02_FM_TRANSMITTER 实验2：积分调频、带宽以及10/40 dB高斯噪声。

    %% 1. 输出目录、随机种子与仿真参数
    if nargin < 1
        outDir = [];
    end
    % 默认载频250Hz；指导书25Hz小于最大频偏，正负频谱重叠，已不再对照。
    if nargin < 2, fc = 250; end
    outDir = labutil.prepare(outDir, sprintf('experiment02_fc%g', fc));
    rng(20261111, 'twister');  % 固定随机种子便于复现；改参数时建议保持种子不变。
    fs = 10000;   % 【验收调参】采样率/Hz；影响差分精度及噪声带宽，建议保持默认。
    duration = 6; % 【验收调参】时长/s；FFT频率间隔约1/duration，建议保持默认。
    % 联动：改变fm或duration时，宜让fm*duration为整数，以满足严格FFT能量校验。
    t = (0:fs * duration - 1) / fs;
    Am = 5;  % 【验收调参】基带幅度；可改2；kf随之调整，保持beta不变，FM波形不变。
    fm = 5;  % 【验收调参】基带频率/Hz；固定beta时，频偏与卡森带宽随fm成比例变化。
    Ac = 1;  % 【验收调参】载波幅度；可改2；噪声功率按实测信号功率同步缩放。
    % 【验收调参】调频指数，无量纲；可改[10 15]；保留2项，建议使用正整数。
    betas = [10 20];
    % 【验收调参】输入SNR/dB；可改[Inf 0 20]；保留3项，Inf表示无噪声。
    % SNR按卡森带宽2(β+1)fm内的噪声功率定义；全采样带宽0~fs/2内的SNR要低得多。
    snrs = [Inf 10 40];
    % 频谱范围随载频、调频指数联动；基带单独放大，便于辨认正负5Hz谱线。
    sidebandView = 1.5 * (max(betas) + 1) * fm;
    spectrumLimit = ceil((fc + sidebandView) / 50) * 50;
    waveWindow = [0 min(0.12, duration)]; % 仅缩短显示窗口，FFT仍使用完整记录。

    %% 2. 产生信源并核验积分计算
    m = Am * cos(2 * pi * fm * t);
    c = Ac * cos(2 * pi * fc * t);

    % 单音积分解析解，并与cumtrapz数值积分交叉核验。
    integral_m = Am / (2 * pi * fm) * sin(2 * pi * fm * t);
    integration_error = max(abs(cumtrapz(t, m) - integral_m));
    assert(integration_error < 1e-6);

    %% 3. 对两种调频指数分别仿真发送机和噪声信道
    records = struct([]);
    tx = cell(1, 2);
    channels = cell(2, 3);
    for ib = 1:2
        beta = betas(ib);
        % 派生量：kf单位rad/(s·V)，由beta自动算出；Am、fm须为正，不直接把kf当beta。
        kf = 2 * pi * beta * fm / Am;
        s = Ac * cos(2 * pi * fc * t + kf * integral_m);
        tx{ib} = s;
        if ib == 1
            h = labutil.fig('FM发送端节点', 3);
            sigs = {m, c, s};
            names = {'调制信号 m(t)', sprintf('载波 c(t)，fc=%g Hz', fc), ...
                sprintf('FM 已调信号，fc=%g Hz，β=%g', fc, beta)};
            for j = 1:3
                subplot(3, 2, 2 * j - 1);
                plot(t, sigs{j}, 'LineWidth', 1.1);
                if j == 1
                    xlim([0 0.6]);
                    ylim(1.15 * [-Am Am]);
                else
                    xlim(waveWindow);
                    ylim(1.15 * [-Ac Ac]);
                end
                grid on;
                title(names{j});
                xlabel('时间 / s');
                ylabel('幅度');

                subplot(3, 2, 2 * j);
                if j == 1
                    labutil.specplot(sigs{j}, fs, [-3*fm 3*fm]);
                else
                    labutil.specplot(sigs{j}, fs, [-spectrumLimit spectrumLimit]);
                end
                title([names{j} ' 幅度谱']);
            end
            labutil.savefig(h, outDir, '01_transmitter_nodes');
        end
        % 信号带宽取卡森带宽，以载频为中心；噪声功率只按此带内部分计入SNR。
        band = [max(fc - (beta + 1) * fm, 0), fc + (beta + 1) * fm];
        h = labutil.fig('不同信噪比下的FM信号', 3);
        for j = 1:3
            [r, n, actual, fullband] = labutil.awgn(s, snrs(j), fs, band);
            channels{ib, j} = r;

            subplot(3, 2, 2 * j - 1);
            plot(t, r, 'LineWidth', 1);
            xlim(waveWindow);
            % 三种信噪比使用一致纵轴，便于直接比较噪声幅度。
            noiseScale = sqrt(mean(s.^2) / 10^(min(snrs) / 10) * (fs / 2) / diff(band));
            ylim([-1 1] * (1.15 * Ac + 4 * noiseScale));
            grid on;
            title(sprintf('fc=%g Hz，β=%g，带内 SNR=%g dB（全带宽 %.1f dB）', ...
                fc, beta, snrs(j), fullband));
            xlabel('时间 / s');
            ylabel('幅度');

            subplot(3, 2, 2 * j);
            labutil.specplot(r, fs, [-spectrumLimit spectrumLimit]);
            title('接收信号幅度谱');
            idx = (ib - 1) * 3 + j;
            records(idx).beta = beta;
            records(idx).kf_rad_per_s_per_V = kf;
            records(idx).target_snr_dB = snrs(j);
            records(idx).measured_snr_dB = actual;
            records(idx).fullband_snr_dB = fullband;
            records(idx).noise_bandwidth_Hz = diff(band);
            records(idx).signal_power = mean(s .^ 2);
            records(idx).noise_power = mean(n .^ 2);
            records(idx).inband_noise_power = labutil.inbandpower(n, fs, band);
            if isfinite(snrs(j))
                % 带内FFT点数远少于全带宽，实测值有统计波动（标准差约4.34/sqrt(带宽*时长) dB）；
                % 容差取6倍标准差且不小于1 dB，避免改参数或种子后偶然触发。
                tolerance = max(1, 6 * 4.34 / sqrt(diff(band) * duration));
                assert(abs(actual - snrs(j)) < tolerance, ...
                    '带内SNR实测 %.2f dB 偏离目标 %g dB。', actual, snrs(j));
            end
        end
        % 文件名按参数组序号固定；改变beta后覆盖同一张图，当前值显示在图标题中。
        labutil.savefig(h, outDir, sprintf('02_channel_group%d', ib));
    end

    %% 4. 比较频谱并验证卡森带宽
    h = labutil.fig('调频指数与卡森带宽', 3);
    bandwidth = struct([]);
    for ib = 1:2
        beta = betas(ib);
        K = ceil(beta + 1);
        orders = -100:100;
        weights = besselj(orders, beta) .^ 2;
        ratio = sum(weights(abs(orders) <= K));
        bandwidth(ib).beta = beta;
        bandwidth(ib).delta_f_Hz = beta * fm;
        bandwidth(ib).carson_bandwidth_Hz = 2 * (beta + 1) * fm;
        bandwidth(ib).orders_per_side = K;
        bandwidth(ib).nominal_line_count = 2 * K + 1;
        bandwidth(ib).complex_envelope_power_fraction = ratio;

        % 用复包络校验各阶边带的功率占比，不受实信号正负频率叠加影响。
        z = exp(1i * beta * sin(2 * pi * fm * t));
        [f, a] = labutil.spectrum(z, fs);
        fftRatio = sum(a(abs(f) <= (beta + 1) * fm + 1e-8) .^ 2) / sum(a .^ 2);
        bandwidth(ib).fft_power_fraction = fftRatio;
        assert(abs(fftRatio - ratio) < 1e-10 && ratio > 0.97);

        subplot(3, 2, ib);
        labutil.specplot(tx{ib}, fs, [-spectrumLimit spectrumLimit]);
        title(sprintf('fc=%g Hz 实 FM，β=%g', fc, beta));

        subplot(3, 2, ib + 2);
        stem(orders * fm, besselj(orders, beta) .^ 2, '.');
        xlim([-sidebandView sidebandView]);
        grid on;
        xline(-K * fm, 'r--', 'LineWidth', 1.5);
        xline(K * fm, 'r--', 'LineWidth', 1.5);
        xlabel('相对载波的频偏 / Hz');
        ylabel('J_n(β)^2');
        title(sprintf('复包络谱线功率，卡森范围占 %.2f%%', ratio * 100));

        subplot(3, 2, ib + 4);
        plot(t, fc + beta * fm * cos(2 * pi * fm * t));
        xlim([0 0.6]);
        yline(0, 'r--', 'LineWidth', 1.5);
        grid on;
        title(sprintf('瞬时频率范围 [%g, %g] Hz', fc - beta * fm, fc + beta * fm));
        xlabel('时间 / s');
        ylabel('瞬时频率 / Hz');
    end
    labutil.savefig(h, outDir, '03_bandwidth_comparison');

    %% 5. 保存信号、信噪比和带宽指标
    noiseTable = struct2table(records);
    bandwidthTable = struct2table(bandwidth);
    writetable(noiseTable, fullfile(outDir, 'noise_metrics.csv'));
    writetable(bandwidthTable, fullfile(outDir, 'bandwidth_metrics.csv'));
    result = struct( ...
        'fs', fs, ...
        'fc', fc, ...
        'fm', fm, ...
        'Am', Am, ...
        'Ac', Ac, ...
        'betas', betas, ...
        'integration_error', integration_error, ...
        'noise_table', noiseTable, ...
        'bandwidth_table', bandwidthTable);
    save(fullfile(outDir, 'signals.mat'), 't', 'm', 'c', 'integral_m', 'tx', 'channels', 'snrs', ...
        'result');
    disp(noiseTable);
    disp(bandwidthTable);
    fprintf('实验2通过。\n');
end
