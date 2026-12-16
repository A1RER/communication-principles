classdef labutil
    % 公共函数：幅度谱、固定目录覆盖输出、绘图、滤波及信噪比。

    methods (Static)

        function d = ensure_dir(d)
            % 已存在的目录直接复用；由各保存函数覆盖同名结果，不清空目录。
            assert(~isfile(d), '输出路径已被同名文件占用：%s', d);
            if ~isfolder(d)
                [ok, message] = mkdir(d);
                assert(ok, '无法创建输出目录：%s', message);
            end
        end

        function d = prepare(d, prefix)
            if nargin < 1 || isempty(d)
                outputRoot = fileparts(fileparts(mfilename('fullpath')));
                d = fullfile(outputRoot, 'simulation', prefix);
            end
            d = labutil.ensure_dir(d);
        end

        function h = fig(name, rows)
            h = figure('Visible', 'off', 'Color', 'w', 'Name', name, ...
                'Position', [50 50 1300 max(500, 240 * rows)]);
        end

        function savefig(h, d, name)
            exportgraphics(h, fullfile(d, [name '.png']), 'Resolution', 200);
            close(h);
        end

        function compareplot(x, reference, simulated, labels, limits)
            % 先画仿真，最后画理论，防止重合曲线盖住理论虚线。
            % labels顺序为：理论/原始参考、仿真1、仿真2（如有）。
            ax = gca;
            hold(ax, 'on');
            colors = [0.00 0.38 0.70; 0.85 0.33 0.05];
            simulatedLines = gobjects(1, numel(simulated));
            visible = find(x >= limits(1) & x <= limits(2));
            markerIndices = visible(round(linspace(1, numel(visible), min(15, numel(visible)))));
            for k = 1:numel(simulated)
                if k == 1
                    simulatedLines(k) = plot(ax, x, simulated{k}, '-', ...
                        'Color', colors(k, :), 'LineWidth', 1.5);
                else
                    % 标记仅用于区分重合曲线；线条仍使用全部采样点。
                    simulatedLines(k) = plot(ax, x, simulated{k}, ':o', ...
                        'Color', colors(k, :), 'LineWidth', 1.2, ...
                        'MarkerIndices', markerIndices, 'MarkerSize', 5, ...
                        'MarkerFaceColor', 'white');
                end
            end
            referenceLine = plot(ax, x, reference, '--', ...
                'Color', [0.10 0.10 0.10], 'LineWidth', 2);
            hold(ax, 'off');
            xlim(ax, limits);

            % 给上下峰值留白，避免曲线和坐标边框重合。
            values = reference(visible);
            for k = 1:numel(simulated)
                values = [values(:); reshape(simulated{k}(visible), [], 1)]; %#ok<AGROW>
            end
            values = values(isfinite(values));
            if ~isempty(values)
                padding = max(0.08 * (max(values) - min(values)), 0.05);
                ylim(ax, [min(values) - padding, max(values) + padding]);
            end
            grid(ax, 'on');
            ax.GridAlpha = 0.12;
            lgd = legend(ax, [referenceLine simulatedLines], labels, ...
                'Location', 'southoutside', 'Orientation', 'horizontal', ...
                'FontSize', 9, 'Box', 'off');
            lgd.ItemTokenSize = [42 16];
        end

        function [f, a] = spectrum(x, fs)
            % 双边幅度谱：单位余弦在正负频率处幅值各为0.5。
            n = numel(x);
            f = (-floor(n / 2):ceil(n / 2) - 1) * fs / n;
            a = abs(fftshift(fft(x))) / n;
        end

        function specplot(x, fs, limits)
            [f, a] = labutil.spectrum(x, fs);
            plot(f, a, 'LineWidth', 1);
            grid on;
            xlim(limits);
            xlabel('频率 / Hz');
            ylabel('双边幅度');
        end

        function y = lowpass(x, fs, cutoff)
            % cutoff从实验三两处调用传入；常规验收在调用处改截止频率，不改这里。
            % 6为单程Butterworth阶数；filtfilt采用双向滤波，等效幅度响应为单程平方。
            [z, p, k] = butter(6, cutoff / (fs / 2));
            [sos, g] = zp2sos(z, p, k);
            y = filtfilt(sos, g, x);
        end

        function y = frontend(x, fs, fc, beta, fm)
            % 卡森带宽外保留余量；跨零频时采用低通，不伪造带通。
            % half为前端半带宽，自动随beta、fm更新；1.5为余量系数，常规验收保持不变。
            half = 1.5 * (beta + 1) * fm;
            if fc > half
                [z, p, k] = butter(4, [fc-half fc+half] / (fs / 2), 'bandpass');
            else
                [z, p, k] = butter(4, (fc + half) / (fs / 2), 'low');
            end
            [sos, g] = zp2sos(z, p, k);
            y = filtfilt(sos, g, x);
        end

        function [r, n, actual, fullband] = awgn(s, target, fs, band)
            % target为信号带宽band=[f1 f2]（Hz，正频率）内的信噪比，不是全采样带宽信噪比。
            % randn白噪声均匀铺满0~fs/2，带内只占(f2-f1)/(fs/2)，故总方差按该比例放大。
            % actual为FFT实测带内SNR；fullband为按全部噪声功率计算的SNR，仅供对照。
            if isinf(target)
                n = zeros(size(s));
                r = s;
                actual = Inf;
                fullband = Inf;
            else
                variance = mean(s .^ 2) / 10 ^ (target / 10) * (fs / 2) / diff(band);
                n = sqrt(variance) * randn(size(s));
                r = s + n;
                actual = 10 * log10(mean(s .^ 2) / labutil.inbandpower(n, fs, band));
                fullband = 10 * log10(mean(s .^ 2) / mean(n .^ 2));
            end
        end

        function p = inbandpower(x, fs, band)
            % 按Parseval定理累加正负频率两侧band内的FFT功率。
            [f, a] = labutil.spectrum(x, fs);
            p = sum(a(abs(f) >= band(1) & abs(f) <= band(2)) .^ 2);
        end

        function [rmse, quality, rho] = score(y, m)
            rmse = sqrt(mean((y - m) .^ 2));
            quality = 10 * log10(mean(m .^ 2) / mean((y - m) .^ 2));
            cc = corrcoef(y, m);
            rho = cc(1, 2);
        end
    end
end
