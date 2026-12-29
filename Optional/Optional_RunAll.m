function Optional_RunAll()
% Run both extensions from the project root: cd Optional; Optional_RunAll
% Each function can also be run separately. Outputs stay in this folder.
Optional_P2_NonKeplerian();
Optional_P3_InverseDynamics();
out = fileparts(mfilename('fullpath'));
files = {'results_optional_P2.mat','results_optional_P3.mat', ...
    'Optional_P2_trajectories.png','Optional_P2_components.png', ...
    'Optional_P2_deltaV.png','Optional_P2_duration_errors.png', ...
    'Optional_P2_validation.png','Optional_P3_approach.png', ...
    'Optional_P3_motion_torques.png'};
for i = 1:numel(files)
    f = dir(fullfile(out,files{i}));
    assert(~isempty(f) && f.bytes>0,'Missing or empty output: %s',files{i});
end
fprintf('\nOPTIONAL CHECKS PASSED (7 PNG, 2 MAT)\nResults in %s\n',out);
end
