function result = exp01_linear_modulation(outDir)
    %EXP01_LINEAR_MODULATION 实验1：线性调制及相干解调。

    %% 1. 输出目录与仿真参数
    if nargin < 1
        outDir = [];
    end
    outDir = labutil.prepare(outDir, 'experiment01');
    % 搜索“验收调参”定位可修改项；每次只改一项，其余恢复默认。
    fs = 100000;     % 【验收调参】采样率/Hz；须大于 2*(2*fc+fm)，建议保持默认。
    fm = 1000;       % 【验收调参】基带频率/Hz；可改500，观察周期加倍、边带靠近载频。
    fc = 10000;      % 【验收调参】载频/Hz；可改8000，观察已调频谱整体平移。
    duration = 0.1;  % 【验收调参】时长/s；影响FFT分辨率，验收建议保持默认。
    % 联动：改变fm须检查第4节cutoff；严格谱线校验要求记录窗包含整数周期。
    t = (0:round(fs * duration) - 1) / fs;

    %% 2. 产生基带、载波和各类已调信号
    m = cos(2 * pi * fm * t);
    c = cos(2 * pi * fc * t);
    am = (1 + m) .* c;
    dsb = m .* c;
    usb = 0.5 * (m .* c - sin(2 * pi * fm * t) .* sin(2 * pi * fc * t));
    lsb = 0.5 * (m .* c + sin(2 * pi * fm * t) .* sin(2 * pi * fc * t));
    assert(fs > 2 * (2 * fc + fm), '采样频率不足以覆盖解调乘法器的最高频率。');

    %% 3. 绘制发送端时域波形与幅度谱
    names = {'基带信号', '载波', 'AM', 'DSB', 'SSB 上边带', 'SSB 下边带'};
    signals = {m, c, am, dsb, usb, lsb};
    for part = 1:2
        h = labutil.fig('调制信号时频特性', 3);
        for j = 1:3
            i = (part - 1) * 3 + j;

            subplot(3, 2, 2 * j - 1);
            plot(t * 1000, signals{i});
            grid on;
            xlim([0 3]);
            title(names{i});
            xlabel('时间 / ms');
            ylabel('幅度');

            subplot(3, 2, 2 * j);
            % 联动：改fc/fm后，显示范围应覆盖正负(fc+fm)；这里只改坐标，不改信号。
            labutil.specplot(signals{i}, fs, [-15000 15000]);
            title([names{i} ' 幅度谱']);
        end
        labutil.savefig(h, outDir, sprintf('01_modulation_%d', part));
    end

    %% 4. 设计低通滤波器并完成 DSB 相干解调
    % 提高FIR阶数改善过渡带，同时保留指导书16阶频响作对照。
    order = 400;    % 【验收调参】FIR阶数；可改200，过渡带变宽、群延时减半；取偶数。
    cutoff = 1500;  % 【验收调参】低通截止/Hz；应高于fm，且与2*fc-fm之间留过渡带。
    b = fir1(order, cutoff / (fs / 2));
    b16 = fir1(16, cutoff / (fs / 2));
    delay = order / 2;  % 派生量：群延时/采样点，随order自动更新，无须手改。
    Hfm = sum(b .* exp(-1i * 2 * pi * fm / fs * (0:order)));
    gain = abs(Hfm);
    mixed = dsb .* c;
    raw = filter(b, 1, mixed);
    aligned = [raw(delay + 1:end), nan(1, delay)];
    % 联动：大幅增大order或缩短duration时，须保证稳态区间存在且已越过滤波瞬态。
    steady = t >= 0.01 & t < duration - 0.01;
    recovered = 2 * aligned / gain;
    rmse = sqrt(mean((recovered(steady) - m(steady)) .^ 2));
    assert(rmse < 0.01, 'DSB 相干解调误差超过容差。');

    %% 5. 绘制相干解调各节点及滤波器响应
    h = labutil.fig('相干解调', 3);

    subplot(3, 2, 1);
    plot(t * 1000, mixed);
    xlim([20 23]);
    grid on;
    title('乘法器输出');
    xlabel('时间 / ms');

    subplot(3, 2, 2);
    labutil.specplot(mixed, fs, [-23000 23000]);
    title('乘法器输出幅度谱');

    subplot(3, 2, 3);
    labutil.compareplot(t * 1000, m / 2, {aligned}, ...
        {'理论 m(t)/2', '仿真输出（已补偿群延时）'}, [20 23]);
    title('低通滤波后的输出');
    xlabel('时间 / ms');

    subplot(3, 2, 4);
    labutil.specplot(aligned(steady), fs, [-5000 5000]);
    title('解调输出幅度谱（稳态段）');

    subplot(3, 2, 5);
    labutil.compareplot(t * 1000, m, {recovered}, ...
        {'原始基带（参考）', '幅度恢复后'}, [20 23]);
    title('乘以 2 并补偿通带增益');
    xlabel('时间 / ms');

    subplot(3, 2, 6);
    [hh, f] = freqz(b, 1, 8192, fs);
    [hh16, ~] = freqz(b16, 1, 8192, fs);
    plot(f, 20 * log10(max(abs(hh), 1e-8)), f, 20 * log10(max(abs(hh16), 1e-8)));
    xlim([0 25000]);
    ylim([-120 5]);
    grid on;
    % 联动：若order改为200，这里的“400阶”也改为“200阶”，避免图例与参数不符。
    legend('400阶 FIR', '指导书16阶 FIR');
    title('低通滤波器幅频响应');
    xlabel('频率 / Hz');
    ylabel('幅度 / dB');
    labutil.savefig(h, outDir, '02_coherent_demodulation');

    %% 6. 比较本地载波存在相位偏差时的解调结果
    % 【验收调参】相差/rad；可改为[0 pi/8 pi/4 pi/2 pi]，观察正交失效与反相。
    % 保留5项、首项为0；首项用于基准计算，后4项对应4个子图。
    phases = [0 pi/8 pi/4 pi/3 pi/2];
    measured = zeros(size(phases));
    phaseOutputs = zeros(numel(phases), numel(t));
    h = labutil.fig('本地载波相位误差', 4);
    h.Position = [50 50 1400 1200];
    phaseLayout = tiledlayout(h, 4, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(phaseLayout, 'DSB 相位误差：同相基准与衰减输出对比');
    visible = find(t * 1000 >= 20 & t * 1000 <= 23);
    theorySamples = visible(round(linspace(1, numel(visible), 19)));
    for j = 1:numel(phases)
        y = filter(b, 1, dsb .* cos(2 * pi * fc * t + phases(j)));
        y = [y(delay + 1:end), nan(1, delay)];
        phaseOutputs(j, :) = y;
        measured(j) = sum(y(steady) .* m(steady)) / sum(m(steady) .^ 2);
        if j > 1
            % 同相基准始终为0.5*m；相差理论已含cos衰减，应与仿真接近。
            nexttile(phaseLayout, 3 * (j - 2) + 1, [1 2]);
            baselineLine = plot(t * 1000, 0.5 * m, '--', ...
                'Color', [0.4 0.4 0.4], 'LineWidth', 1.4);
            hold on;
            simulationLine = plot(t * 1000, y, '-', ...
                'Color', [0 0.38 0.70], 'LineWidth', 1.6);
            theoryLine = plot(t(theorySamples) * 1000, ...
                0.5 * cos(phases(j)) * m(theorySamples), 'o', ...
                'Color', [0.85 0.33 0.05], 'MarkerSize', 6, 'LineWidth', 1.3);
            hold off;
            xlim([20 23]);
            ylim([-0.6 0.6]);
            yticks([-0.5 -0.25 0 0.25 0.5]);
            grid on;
            title(sprintf('相位偏移 %.1f 度，cos(φ) = %.4f', ...
                phases(j) * 180 / pi, cos(phases(j))));
            xlabel('时间 / ms');
            ylabel('幅度');
            legend([baselineLine theoryLine simulationLine], ...
                {'同相基准 0.5 m(t)', '相差理论 0.5 cos(φ) m(t)', '仿真（补偿群延时）'}, ...
                'Location', 'southoutside', 'Orientation', 'horizontal', ...
                'FontSize', 9, 'Box', 'off');

            % 幅度取绝对值；若相差改为pi，反相应观察左侧波形。
            nexttile(phaseLayout, 3 * (j - 1));
            amplitudes = [0.5, abs(0.5 * cos(phases(j))), abs(measured(j))];
            bars = bar(1:3, amplitudes, 0.6, 'FaceColor', 'flat');
            bars.CData = [0.4 0.4 0.4; 0.85 0.33 0.05; 0 0.38 0.70];
            xticks(1:3);
            xticklabels({'同相基准', '相差理论', '仿真'});
            ylim([0 0.6]);
            yticks(0:0.1:0.5);
            grid on;
            title('输出幅度（取绝对值）');
            ylabel('幅度 / 单位基带幅度');
            for k = 1:3
                text(k, amplitudes(k) + 0.025, sprintf('%.4f', amplitudes(k)), ...
                    'HorizontalAlignment', 'center', 'FontSize', 10);
            end
        end
    end
    labutil.savefig(h, outDir, '03_phase_offsets');

    %% 7. 核验幅度衰减和频谱特性
    theory = 0.5 * cos(phases);
    assert(max(abs(measured - gain * theory)) < 1e-5, '相位衰减规律校验失败。');
    phaseTable = table(phases(:) * 180 / pi, theory(:), measured(:), measured(:) / gain, ...
        'VariableNames', {'phase_deg', 'theoretical_gain', 'measured_gain', ...
        'passband_corrected_gain'});
    writetable(phaseTable, fullfile(outDir, 'phase_metrics.csv'));
    % 联动：以下容差针对单位幅度、整数周期采样；任意频率/幅度改动需复核理论值。
    at = @(x, f0) abs(sum(x .* exp(-1i * 2 * pi * f0 * t))) / numel(t);
    assert(abs(at(am, fc) - 0.5) < 1e-10 && at(dsb, fc) < 1e-10);
    assert(abs(at(dsb, fc + fm) - 0.25) < 1e-10 && abs(at(dsb, fc - fm) - 0.25) < 1e-10);
    assert(at(usb, fc - fm) < 1e-10 && abs(at(usb, fc + fm) - 0.25) < 1e-10);
    assert(at(lsb, fc + fm) < 1e-10 && abs(at(lsb, fc - fm) - 0.25) < 1e-10);

    %% 8. 保存原始信号和数值指标
    result = struct( ...
        'fs', fs, ...
        'fm', fm, ...
        'fc', fc, ...
        'fir_order', order, ...
        'cutoff', cutoff, ...
        'group_delay_samples', delay, ...
        'passband_gain', gain, ...
        'reconstruction_rmse', rmse, ...
        'phase_table', phaseTable, ...
        'signal_powers', [mean(am .^ 2), mean(dsb .^ 2), mean(usb .^ 2)]);
    save(fullfile(outDir, 'signals.mat'), 't', 'm', 'c', 'am', 'dsb', 'usb', 'lsb', 'mixed', ...
        'raw', 'aligned', 'recovered', 'phaseOutputs', 'b', 'result');
    disp(phaseTable);
    fprintf('实验1通过，幅度恢复后 RMSE = %.6g\n', rmse);
end
