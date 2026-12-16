function result = exp03_fm_receiver(outDir)
    %EXP03_FM_RECEIVER 差分整流、差分Hilbert包络两种非相干解调。
    % 载频取250Hz（指导书25Hz小于最大频偏，正负频谱重叠，不适合包络鉴频，已不再对照）。
    % 比较两种调频指数、两种鉴频方法及多种信噪比。

    %% 1. 输出目录、随机种子与仿真参数
    if nargin < 1
        outDir = [];
    end
    outDir = labutil.prepare(outDir, 'experiment03');
    rng(20261112, 'twister');  % 固定种子便于复现；不同案例仍使用各自的噪声样本。
    fs = 10000;   % 【验收调参】采样率/Hz；须充分覆盖FM频谱，并保证差分精度。
    duration = 6; % 【验收调参】时长/s；默认按1~5秒计算指标，不宜单独缩短。
    t = (0:fs * duration - 1) / fs;
    Am = 5; % 【验收调参】基带幅度；改变后kf自动调整，恢复信号的目标幅度随之变化。
    fm = 5; % 【验收调参】基带频率/Hz；改变时检查下方两处8Hz低通及频谱显示范围。
    % 【验收调参】可改[10 15]，保留2个正整数。
    betas = [10 20];
    % 【验收调参】载频/Hz；须大于1.5*(max(betas)+1)*fm，使正负频谱分离；可写多个值对照。
    carriers = 250;
    % 【验收调参】卡森带宽内的输入SNR/dB；首项Inf表示无噪声；图中标签自动更新。
    % 5、0 dB接近或低于FM门限（前端约4、-1 dB），用于观察门限效应。
    snrs = [Inf 40 10 5 0];

    %% 2. 产生信源并确定差分后的时间轴和稳态区间
    m = Am * cos(2 * pi * fm * t);
    integral_m = Am / (2 * pi * fm) * sin(2 * pi * fm * t);
    tm = (t(1:end - 1) + t(2:end)) / 2;
    mm = Am * cos(2 * pi * fm * tm);
    % 联动：改变duration或滤波器后，确认稳态区间存在且排除了两端瞬态。
    valid = tm >= 1 & tm < 5;
    rows = struct([]);
    cases = cell(numel(carriers), numel(betas), numel(snrs));
    k = 0;

    %% 3. 遍历载频、调频指数和信噪比，完成两种解调
    for ic = 1:numel(carriers)
        fc = carriers(ic);
        for ib = 1:numel(betas)
            beta = betas(ib);
            % 派生量：按当前beta、fm和Am计算灵敏度，发射与解调使用同一个kf。
            kf = 2 * pi * beta * fm / Am;
            s = cos(2 * pi * fc * t + kf * integral_m);
            clean_front = labutil.frontend(s, fs, fc, beta, fm);
            % 与实验二相同，SNR按卡森带宽内的噪声功率定义。
            band = [max(fc - (beta + 1) * fm, 0), fc + (beta + 1) * fm];
            h = labutil.fig('两种方法解调对比', numel(snrs));
            h.Position(3) = 1800;
            for isn = 1:numel(snrs)
                [r, noise, actual, fullband] = labutil.awgn(s, snrs(isn), fs, band);
                front = labutil.frontend(r, fs, fc, beta, fm);

                % 理想放大及包络归一化限幅，消除幅度变化并保留相位。
                % 不使用sign硬限幅：其差分是脉冲，不适合本包络鉴频模型。
                amplified = 2 * front;
                analytic = hilbert(amplified);
                limited = real(analytic ./ max(abs(analytic), 1e-12));
                differentiated = diff(limited) * fs;

                % 方法1：全波整流，利用正弦绝对值均值2/pi补偿增益。
                rectified = abs(differentiated);
                % 【验收调参】第三个实参8为低通截止/Hz；须与方法2同步修改。
                % 应让5Hz基带处于通带；截止过低会衰减基带，过高会引入噪声和纹波。
                envelope1 = labutil.lowpass(rectified, fs, 8) * pi / 2;

                % 方法2：先差分，再构造差分信号的解析信号，取模和低通。
                envelope2 = abs(hilbert(differentiated));
                % 【验收调参】此处8Hz须与方法1一致；不是采样率，也不是滤波器阶数。
                filtered2 = labutil.lowpass(envelope2, fs, 8);
                demod1 = (envelope1 - 2 * pi * fc) / kf;
                demod2 = (filtered2 - 2 * pi * fc) / kf;
                outputs = {demod1, demod2};
                labels = {'差分整流', '差分 Hilbert 包络'};
                errs = zeros(1, 2);
                qs = zeros(1, 2);
                for method = 1:2
                    [err, q, rho] = labutil.score(outputs{method}(valid), mm(valid));
                    errs(method) = err;
                    qs(method) = q;
                    k = k + 1;
                    rows(k).fc_Hz = fc;
                    rows(k).beta = beta;
                    rows(k).input_snr_dB = snrs(isn);
                    rows(k).measured_input_snr_dB = actual;
                    rows(k).fullband_snr_dB = fullband;
                    rows(k).method = string(labels{method});
                    rows(k).rmse = err;
                    rows(k).output_signal_to_error_dB = q;
                    rows(k).correlation = rho;
                    rows(k).frontend_snr_dB = 10 * log10( ...
                        mean(clean_front(valid) .^ 2) / ...
                        mean((front(valid) - clean_front(valid)) .^ 2));
                    % 联动：这是默认250Hz、高信噪比工况的恢复检查；大改参数须复核条件。
                    if fc == 250 && (isinf(snrs(isn)) || snrs(isn) == 40)
                        assert(err < 0.2 && rho > 0.995, '满足条件的FM解调质量不达标。');
                    end
                end

                subplot(numel(snrs), 3, 3 * isn - 2);
                labutil.compareplot(tm, mm, {demod1, demod2}, ...
                    {'原始基带（参考）', '差分整流', '差分 Hilbert'}, [2 2.4]);
                xlabel('时间 / s');
                ylabel('幅度');
                title(sprintf('fc=%g Hz，β=%g，带内 SNR=%g dB', fc, beta, snrs(isn)));

                % 误差曲线覆盖整个稳态段、纵轴各行自适应：波形图上看不出的小误差
                % 以及门限附近偶发的尖峰噪声在这里可见，量级见标题中的RMSE。
                subplot(numel(snrs), 3, 3 * isn - 1);
                plot(tm(valid), demod1(valid) - mm(valid), ...
                    tm(valid), demod2(valid) - mm(valid), ':', 'LineWidth', 1);
                xlim([1 5]);
                grid on;
                xlabel('时间 / s');
                ylabel('误差');
                title(sprintf('恢复误差：RMSE %.3f / %.3f，输出信号/误差 %.1f / %.1f dB', ...
                    errs(1), errs(2), qs(1), qs(2)));
                legend('差分整流', '差分Hilbert', 'Location', 'northeast', 'FontSize', 8);

                subplot(numel(snrs), 3, 3 * isn);
                [f, a1] = labutil.spectrum(demod1(valid), fs);
                [~, a2] = labutil.spectrum(demod2(valid), fs);
                plot(f, a1, f, a2);
                xlim([-30 30]);
                grid on;
                title('稳态解调输出幅度谱');
                xlabel('频率 / Hz');
                ylabel('双边幅度');
                legend('差分整流', '差分Hilbert');
                cases{ic, ib, isn} = struct( ...
                    'received', r, ...
                    'front', front, ...
                    'limited', limited, ...
                    'differentiated', differentiated, ...
                    'rectified', rectified, ...
                    'hilbert_envelope', envelope2, ...
                    'demod_rectifier', demod1, ...
                    'demod_hilbert', demod2, ...
                    'fc', fc, ...
                    'beta', beta, ...
                    'snr', snrs(isn));
                if isinf(snrs(isn))
                    hp = labutil.fig('无噪声接收机各节点', 4);
                    set(hp, 'Position', [50 50 1400 1100]);
                    tiles = tiledlayout(hp, 4, 2, 'TileSpacing', 'loose', 'Padding', 'loose');
                    nodeTime = {t, t, t, tm, tm, tm, tm, tm};
                    nodeSignal = {r, amplified, limited, differentiated, rectified, envelope2, ...
                        demod1, demod2};
                    nodeNames = {'接收FM信号', '前端滤波并放大', '包络归一化限幅', '差分输出', '全波整流', '差分后Hilbert包络', ...
                        '方法1解调输出', '方法2解调输出'};
                    for j = 1:8
                        nexttile(tiles, j);
                        plot(nodeTime{j}, nodeSignal{j}, 'LineWidth', 1.1);
                        if j <= 5
                            window = [2 2.12]; % 高频节点局部放大，保留疏密与包络变化。
                            suffix = '（局部放大）';
                        else
                            window = [2 2.4]; % 包络与基带展示两个完整周期。
                            suffix = '';
                        end
                        xlim(window);
                        shown = nodeSignal{j}(nodeTime{j} >= window(1) & nodeTime{j} <= window(2));
                        margin = max(0.1 * (max(shown) - min(shown)), 0.05);
                        ylim([min(shown)-margin max(shown)+margin]);
                        grid on;
                        title([nodeNames{j} suffix]);
                        xlabel('时间 / s');
                        ylabel('幅度');
                    end
                    sgtitle(sprintf('fc=%g Hz，β=%g，无噪声', fc, beta));
                    % 文件名含载频；beta用固定组号，改变beta后覆盖同名图片。
                    labutil.savefig(hp, outDir, sprintf('nodes_fc%g_group%d', fc, ib));
                end
            end
            labutil.savefig(h, outDir, sprintf('demod_fc%g_group%d', fc, ib));
        end
    end

    %% 4. 汇总指标并比较解调质量
    metrics = struct2table(rows);
    writetable(metrics, fullfile(outDir, 'receiver_metrics.csv'));
    h = labutil.fig('调频指数和噪声对解调质量的影响', numel(carriers));
    snrLabels = arrayfun(@(value) sprintf('%g dB', value), snrs, 'UniformOutput', false);
    snrLabels(isinf(snrs)) = {'无噪声'};
    for ic = 1:numel(carriers)
        for method = 1:2
            subplot(numel(carriers), 2, (ic - 1) * 2 + method);
            hold on;
            for ib = 1:numel(betas)
                selected = metrics.fc_Hz == carriers(ic) ...
                    & metrics.beta == betas(ib) ...
                    & metrics.method == string(labels{method});
                vals = metrics.output_signal_to_error_dB(selected);
                plot(1:numel(snrs), vals, '-o', 'DisplayName', sprintf('β=%g', betas(ib)));
            end
            xticks(1:numel(snrs));
            xticklabels(snrLabels);
            grid on;
            legend('Location', 'best');
            xlabel('卡森带宽内输入 SNR');
            title(sprintf('fc=%g Hz，%s', carriers(ic), labels{method}));
            ylabel('输出信号/总误差 / dB');
        end
    end
    labutil.savefig(h, outDir, 'quality_comparison');

    %% 5. 保存全部中间节点与结果
    result = struct( ...
        'fs', fs, ...
        'fm', fm, ...
        'Am', Am, ...
        'carriers', carriers, ...
        'betas', betas, ...
        'snrs', snrs, ...
        'metrics', metrics);
    save(fullfile(outDir, 'signals.mat'), 't', 'tm', 'm', 'mm', 'valid', 'cases', 'result', ...
        '-v7.3');
    disp(metrics);
    fprintf('实验3完成。载频为 %s Hz，恢复质量见指标表。\n', mat2str(carriers));
end
