function check_titan_finite(fields,stage,step,time_years,kc,output_dir)
% Detection only. Valid fields and the numerical method are unchanged.
names=fieldnames(fields);bad=struct();detected=false;
for k=1:numel(names)
    value=fields.(names{k});
    if issparse(value),value=nonzeros(value);end
    count_nan=sum(isnan(value(:)));count_inf=sum(isinf(value(:)));
    if count_nan || count_inf
        bad.(names{k})=struct('nan_count',count_nan,'inf_count',count_inf);
        detected=true;
    end
end
if ~detected,return;end
event=struct('status','stopped_nonfinite','stage',stage,'step',step, ...
    'flow_time_years',time_years,'kc_m2',kc,'fields',bad,'detected_local',datestr(now,30));
save(fullfile(output_dir,'NAN_STOP_fields.mat'),'fields','event','-v7.3');
fid=fopen(fullfile(output_dir,'NAN_STOP.json'),'w');assert(fid>=0);
fprintf(fid,'%s',jsonencode(event));fclose(fid);
error('Titan:NonfiniteDetected', ...
    'Titan stopped: NaN/Inf in %s, kc=%.12g, step=%d, t=%.17g yr. See NAN_STOP.json.',stage,kc,step,time_years);
end
