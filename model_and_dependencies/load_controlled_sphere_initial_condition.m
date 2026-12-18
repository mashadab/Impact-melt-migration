function initial = load_controlled_sphere_initial_condition(case_id,filename)
% Load an eight-case spherical initial state, build its grid, and verify it.
% This performs NO flow solve and NO time advancement.
% Example: s=load_controlled_sphere_initial_condition('base');
if nargin<1,case_id='base';end
case_id=validatestring(case_id,{'base','volume_100','volume_50','volume_10', ...
    'temperature_m10','temperature_0','shell_100','shell_150'});
root=fileparts(fileparts(mfilename('fullpath')));
if nargin<2 || isempty(filename)
    filename=fullfile(root,'Output','controlled_sphere_initial_conditions_8_cases','states',[case_id '.mat']);
end
assert(isfile(filename),'Initial state missing. Run make_controlled_sphere_initial_conditions.py first.');
data=load(filename,'initial');initial=data.initial;
assert(strcmp(initial.case_id,case_id),'Initial-state case ID does not match requested case.');
initial.Grid=build_stokes_grid_cyl(initial.Gridp);
G=initial.Grid.p;d=initial.length_scale_m;
assert(initial.step==0 && initial.time_years==0);
assert(G.N==numel(initial.phi) && numel(initial.T)==G.N && numel(initial.H)==G.N);
assert(all(initial.phi>=0 & initial.phi<=1));
assert(max(abs(G.V*d^3-initial.cell_volume_m3))<1e-8*max(initial.cell_volume_m3));
assert(abs(sum(initial.phi.*G.V)*d^3-initial.melt_volume_target_m3)<1e-7*initial.melt_volume_target_m3);
[~,Z]=meshgrid(G.xc,G.yc);lower=Z(:)<0;
assert(all(initial.phi(lower)==0));
assert(max(abs(initial.temperature_K(lower)-initial.melting_temperature_K))<1e-10);
m=initial.material;DT=initial.temperature_scale_K;Tref=initial.temperature_reference_K;
mix=m.rho_w_kg_m3*m.latent_heat_J_kg/(m.rho_i_kg_m3*m.cp_i_J_kgK*DT);
[Tr,Pr]=enthMelt(initial.H,mix,@(h)h+1,@(h)h/mix, ...
    @(h)h*(m.rho_i_kg_m3*m.cp_i_J_kgK)/(m.rho_w_kg_m3*m.cp_w_J_kgK) ...
        -m.latent_heat_J_kg/(DT*m.cp_w_J_kgK)+1);
assert(max(abs(Pr-initial.phi))<1e-12);
assert(max(abs(Tr*DT+Tref-initial.temperature_K))<1e-10);
initial.source_file=filename;
end
