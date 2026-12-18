function summary = verify_Titan_S3
% Check Titan setup and three steps of the corrected shared solver.
root=fileparts(mfilename('fullpath'));addpath(root);
out=fullfile(root,'..','Output',['Titan_S3_check_' datestr(now,'yyyymmdd_HHMMSS')]);
for name={'darcy_stokes_2D_cases.m','run_darcy_stokes_case.m','Titan_wrapper_noflow.m'}
    messages=checkcode(fullfile(root,name{1}),'-id');
    assert(~any(strcmp({messages.id},'PARSE')),'Parse error in %s',name{1});
end
o=struct('initial_only',true,'save_state_snapshots',true,'max_steps',3, ...
    'snapshot_steps',[0 1 3],'output_dir',fullfile(out,'initial'));
r=run_darcy_stokes_case('impact_melt_titan',o);
assert(strcmp(r.status,'initialized') && r.completed_steps==0 && r.time_years==0);
assert(strcmp(r.Grid.p.geom,'cylindrical_rz') && isequal(r.mesh,[50 180]));
assert(r.length_scale_m==20e3 && r.surface_temperature_K==94 && r.gravity_m_s2==1.352);
assert(r.temperature_reference_K==94 && r.temperature_scale_K==179);
assert(r.permeability_exponent==3 && r.kc==1.85e-8);
assert(r.correct_head_reference && r.use_actual_conductivity_timestep);
assert(r.enthalpy_dirichlet_count==50);
G=r.Grid.p;d=r.length_scale_m;
assert(abs(G.xmax*d-20e3)<1e-9 && abs(G.ymin*d+12e3)<1e-9 && abs(G.ymax*d-60e3)<1e-9);
assert(abs(sum(G.V)*d^3/(pi*(20e3)^2*72e3)-1)<1e-12);
[~,Z]=meshgrid(G.xc,G.yc);lower=Z(:)<0;shell=~lower;
assert(nnz(lower)==30*50 && all(r.full_phi(lower,1)==0));
assert(max(abs(r.full_T_K(lower,1)-273))<1e-10);

% Compare all shell values against the interpolation in the old Titan setup.
Pdata=importdata(fullfile(root,'..','Shigeru_data','hc10_melt_t0.dat'));
Tdata=importdata(fullfile(root,'..','Shigeru_data','hc10_temp_t0.dat'));
[Xs,Zs]=meshgrid(linspace(0,20,50),linspace(0,60,150));
P=griddata(Pdata(:,1),Pdata(:,2),Pdata(:,3),Xs,Zs)/100;
Tk=griddata(Tdata(:,1),Tdata(:,2),Tdata(:,3),Xs,Zs);
P(P<0 | isnan(P))=0;Tk(isnan(Tk))=94;
assert(isequal(r.full_phi(shell,1),P(:)));
assert(max(abs(r.full_T_K(shell,1)-Tk(:)))<1e-10);
assert(any(P(:)>0) && all(isfinite(r.full_H(:))) && all(isfinite(r.full_T_K(:))));
expected_melt=sum(r.full_phi(shell,1).*G.V(shell))*d^3;
assert(abs(r.initial_shell_melt_m3/expected_melt-1)<1e-12);
assert(r.melt_budget.interface_z_m==0 && r.melt_budget.initial_volume_m3(3)==0);
initial_shell_melt_km3=expected_melt/1e9;
% Report the input's thermodynamic adjustment separately from transport.
cpi=185+7.037*273;mix=1000*334e3/(920*cpi*r.temperature_scale_K);
[~,phase_phi]=enthMelt(r.final_state.H,mix,@(h)h+1,@(h)h/mix, ...
    @(h)h*(920*cpi)/(1000*4186)-334e3/(r.temperature_scale_K*4186)+1);
phase_recovered_initial_shell_melt_km3=sum(phase_phi(shell).*G.V(shell))*d^3/1e9;

o.initial_only=false;o.output_dir=fullfile(out,'three_steps');
r=Titan_wrapper_noflow(3,o);
assert(strcmp(r.status,'completed') && r.completed_steps==3);
assert(all(diff(r.time_years)>0) && all(diff(r.history(:,1))>0));
assert(all(isfinite(r.final_state.H)) && all(isfinite(r.final_state.v_s_dimensionless)));
assert(all(isfinite(r.final_state.q_r_dimensionless)) && all(isfinite(r.final_state.p_head_dimensionless)));
assert(all(r.final_state.phi>=0 & r.final_state.phi<=1));
assert(max(abs(r.full_T_K(G.dof_ymax,end)-94))<1e-10);
assert(r.max_boundary_solid_flux==0 && r.max_boundary_darcy_flux==0 && r.max_boundary_advective_heat_flux==0);
assert(r.max_base_conductive_heat_flux==0);
assert(r.max_enthalpy_balance_error<1e-10*max(1,abs(r.initial_enthalpy_total)));
assert(height(r.melt_budget.history)==4 && isfile(fullfile(o.output_dir,'melt_budget.csv')));
assert(isfile(fullfile(o.output_dir,'progress.json')) && isfile(fullfile(o.output_dir,'checkpoint.mat')));
for step=[0 1 3]
    s=load(fullfile(o.output_dir,'states',sprintf('state_%08d.mat',step)),'state');
    idx=find(r.steps==step,1);
    assert(isequal(s.state.phi,r.full_phi(:,idx)) && isequal(s.state.temperature_K,r.full_T_K(:,idx)));
end
final_volume=sum(r.final_state.phi(shell).*G.V(shell))*d^3;
assert(abs(r.melt_budget.liquid_volume_m3(end,2)/final_volume-1)<1e-12);
summary=struct('initialization_verified',true,'steps',3,'time_years',r.time_years(end), ...
    'initial_shell_melt_km3',initial_shell_melt_km3, ...
    'phase_recovered_initial_shell_melt_km3',phase_recovered_initial_shell_melt_km3, ...
    'initial_phase_recovery_fractional_loss',1-phase_recovered_initial_shell_melt_km3/initial_shell_melt_km3, ...
    'max_material_boundary_flux',max(r.max_boundary_solid_flux,r.max_boundary_darcy_flux), ...
    'max_enthalpy_balance_error',r.max_enthalpy_balance_error,'output_dir',out);

% Exercise the shared basal-heat and depletion controls for the new key too.
o=struct('max_steps',1,'basal_heat_flux',1,'stop_on_melt_loss',true, ...
    'remaining_melt_fraction',0.999,'output_dir',fullfile(out,'basal_heat_and_stop'));
r=run_darcy_stokes_case('impact_melt_titan',o);
assert(r.max_base_conductive_heat_flux==1 && r.max_base_solid_flux==0 && r.max_base_darcy_flux==0);
assert(r.depletion_reached==(r.remaining_shell_melt_fraction<=0.999));
if r.depletion_reached,assert(strcmp(r.status,'melt_depleted'));else,assert(strcmp(r.status,'step_limit'));end
assert(r.max_enthalpy_balance_error<1e-10*max(1,abs(r.initial_enthalpy_total)));
summary.basal_heat_and_depletion_controls_verified=true;
fid=fopen(fullfile(out,'verification.json'),'w');fprintf(fid,'%s',jsonencode(summary));fclose(fid);
fprintf('TITAN_S3_VERIFIED %s\n',jsonencode(summary));
end
