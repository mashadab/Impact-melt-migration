function preflight_Titan_surface_boundary(sweep)
runtime=fullfile(sweep,'runtime','model_and_dependencies');addpath(runtime,'-begin');
for name={'darcy_stokes_2D_cases.m','run_darcy_stokes_case.m','run_Titan_until_depleted.m'}
 messages=checkcode(fullfile(runtime,name{1}),'-id');
 assert(~any(strcmp({messages.id},'PARSE')),'Parse error.');
end
source=fileread(fullfile(runtime,'darcy_stokes_2D_cases.m'));
assert(contains(source,'T_t = 100;'));
assert(contains(source,'if is_titan, T_t = 94; end'));
assert(~contains(source,'surface_nonT=(94-T_t)/DT;'));
assert(contains(source,'ncVec = comp_mean_corners(Tplot,-1,Grid.p);'));
assert(contains(source,'u = solve_lbvp(L,fs,B,Param.g,N);'));
assert(~contains(source,'solve_checked_titan_flow'));
assert(contains(source,'check_titan_finite'));
assert(~contains(source,'cornerTemp'));
guard_dir=fullfile(sweep,'guard_test');if ~isfolder(guard_dir),mkdir(guard_dir);end
for gi=1:2
 if gi==1,values=[1 NaN];else,values=sparse([1 Inf]);end
 caught=false;
 try
  check_titan_finite(struct('test_values',values),'deliberate_test',gi,0,1.85e-8,guard_dir);
 catch exception
  caught=strcmp(exception.identifier,'Titan:NonfiniteDetected');
 end
 assert(caught,'NaN/Inf guard did not stop.');
end
fprintf('NAN_INF_GUARD_VERIFIED\n');
queue=jsondecode(fileread(fullfile(sweep,'queue.json')));records=cell(1,numel(queue.cases));
for k=1:numel(queue.cases)
 c=queue.cases(k);target=fullfile(sweep,'preflight',sprintf('kc_%.3e',c.kc_m2));
 o=struct('kc',c.kc_m2,'max_steps',2,'save_state_snapshots',true,'snapshot_steps',[0 1 2], ...
 'retain_full_field_history',false,'legacy_outputs',false,'evolve_tracers',false,'output_dir',target);
 r=run_darcy_stokes_case('impact_melt_titan',o);
 assert(r.surface_temperature_K==94 && r.completed_steps==2);
 assert(r.temperature_reference_K==94 && r.temperature_scale_K==179);
 first=load(fullfile(target,'states','state_00000000.mat'),'state');
 last=load(fullfile(target,'states','state_00000002.mat'),'state');
 assert(first.state.temperature_reference_K==94 && first.state.temperature_scale_K==179);
 assert(last.state.temperature_reference_K==94 && last.state.temperature_scale_K==179);
 [~,Z]=meshgrid(first.state.radius_m,first.state.elevation_m);
 assert(all(abs(first.state.temperature_K(Z(:)<0)-273)<1e-8));
 top=r.Grid.p.dof_ymax;
 assert(all(abs(last.state.temperature_K(top)-94)<1e-8));
 assert(all(isfinite(last.state.solid_velocity_m_s)) && all(isfinite(last.state.darcy_flux_m_s)));
 assert(all(isfinite(r.history(:))));
 assert(abs(r.initial_shell_melt_m3/1e9-232.33773297246157)<1e-8);
 records{k}=struct('kc_m2',c.kc_m2,'surface_K',94,'temperature_reference_K',94,'temperature_scale_K',179, ...
 'steps',r.completed_steps,'time_years',r.history(end,1),'top_min_K',min(last.state.temperature_K(top)), ...
 'top_max_K',max(last.state.temperature_K(top)),'finite_saved_flow',true);
 fprintf('PREFLIGHT_OK kc=%.3e surface=%.9g K steps=%d\n',c.kc_m2,records{k}.top_min_K,r.completed_steps);
 clear r first last;
end
fid=fopen(fullfile(sweep,'preflight_verified.json'),'w');
fprintf(fid,'%s',jsonencode(struct('passed',true,'titan_T_t_K',94,'titan_DT_K',179,'records',{records})));fclose(fid);
end
