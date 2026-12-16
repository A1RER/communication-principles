function resultDir = run_all()
%RUN_ALL 运行四个实验。每次使用新目录，返回其绝对路径。
    root = fileparts(fileparts(mfilename('fullpath')));
    resultDir = fullfile(root, 'simulation');
    if isfolder(resultDir)
        resultDir = tempname(root);
    end
    labutil.ensure_dir(resultDir);
    diary(fullfile(resultDir, 'matlab_log.txt'));
    cleanup = onCleanup(@() diary('off'));
    fprintf('MATLAB %s\n%s\n', version, resultDir);
    exp01_linear_modulation(fullfile(resultDir, 'experiment01'));
    exp02_fm_transmitter(fullfile(resultDir, 'experiment02_fc250'), 250);
    exp03_fm_receiver(fullfile(resultDir, 'experiment03'));
    exp04_psk(fullfile(resultDir, 'experiment04'));
    fprintf('四项实验及数值检查完成。\n');
end
