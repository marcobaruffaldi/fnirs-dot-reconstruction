% Entry point for the original DOT/fNIRS coursework analysis.
projectRoot = fileparts(mfilename('fullpath'));
cd(projectRoot);
check_project_inputs(projectRoot);

% Recreate the original plotting colormap from the distributed RGB table.
if ~isfile(fullfile(projectRoot, 'greyJet.mat'))
    greyJet = readmatrix(fullfile(projectRoot, 'assets', 'greyJet_rgb.csv'));
    save(fullfile(projectRoot, 'greyJet.mat'), 'greyJet');
end

Hw2_Group2;
