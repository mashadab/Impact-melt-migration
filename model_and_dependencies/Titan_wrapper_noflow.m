function result = Titan_wrapper_noflow(max_steps,options)
% Titan impact melt with the corrected shared S3 solver. Default: one step.
% Example: r=Titan_wrapper_noflow(3,struct('save_state_snapshots',true));
if nargin<1,max_steps=1;end
if nargin<2,options=struct();end
options.max_steps=max_steps;
result=run_darcy_stokes_case('impact_melt_titan',options);
end
