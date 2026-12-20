function result = impact_melt_migration(case_key, options)
%IMPACT_MELT_MIGRATION Evolve impact melt with the discrete Darcy–Stokes model.
% From the repository root, run
%   result = impact_melt_migration('impact_melt_europa', max_steps=3);
% Fields are returned in memory. Use max_steps=0 to inspect the initial state.
% Based on the model by Evan Carnahan and Mohammad Afzal Shadab. See LICENSE.
arguments
    case_key (1,:) char {mustBeMember(case_key, {'impact_melt_europa', ...
        'impact_melt_titan','porosity_wave','centered_water','controlled_sphere'})}
    options.max_steps (1,1) double {mustBeFinite,mustBeInteger,mustBeNonnegative} = 10
    options.final_years (1,1) double {mustBeReal,mustBeNonnegative} = Inf
    options.kc (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.eta_0 (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1e14
    options.E_a (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 50e3
    options.fn (1,:) char = '03321'
    options.basal_heat_flux (1,1) double {mustBeReal,mustBeFinite} = 0
    options.initial_condition_file (1,1) string = ""
    options.controlled_case_id (1,:) char = 'base'
end

addpath(fullfile(fileparts(mfilename('fullpath')),'src'));

is_wave = strcmp(case_key,'porosity_wave');
fixed_surface = ~ismember(case_key,{'porosity_wave','centered_water'});
if ~isfield(options,'kc')
    options.kc = 1.85e-8;
    if is_wave
        options.kc = 5.6e-11;
    end
end
assert(~is_wave || options.kc > 0, 'The porosity-wave grid requires positive kc.');
assert(fixed_surface || options.basal_heat_flux == 0, 'This case has an insulated base.');

initial = setup_case(case_key,options);
Grid = initial.Grid;
cells = Grid.p;
length_m = initial.length_m;
T_ref = initial.reference_K;
T_melt = 273;
delta_T = T_melt-T_ref;
T = initial.T(:);
phi = initial.phi(:);
[~,Z] = meshgrid(cells.xc,cells.yc);

% Scales for the nondimensional equations and phase change.
rho_water = 1000;                 % kg/m^3
rho_ice = initial.rho_ice;
gravity = initial.gravity;
cp_ice = 185 + 7.037*T_melt;      % J/(kg K)
cp_water = 4186;                  % J/(kg K)
latent_heat = 334e3;              % J/kg
k_ice = 3.3;                      % W/(m K)
k_water = 0.56;                   % W/(m K)
thermal_diffusivity = k_ice/(rho_ice*cp_ice);
time_s = length_m^2/thermal_diffusivity;
seconds_per_year = 3.154e7;
latent_enthalpy = (rho_water*latent_heat)/(rho_ice*cp_ice*delta_T);
enthalpy = @(T,phi) (1-phi).*(T-1) + ...
    (phi*rho_water)./(rho_ice*cp_ice*delta_T).*(latent_heat+cp_water*delta_T*(T-1));
ice_temperature = @(H) H+1;
melt_fraction = @(H) H*(rho_ice*cp_ice*delta_T)/(rho_water*latent_heat);
water_temperature = @(H) H*(rho_ice*cp_ice)/(rho_water*cp_water) ...
    - latent_heat/(delta_T*cp_water)+1;
H = enthalpy(T,phi);
if isfield(initial,'H')
    assert(max(abs(H-initial.H)) < 1e-12,'The saved sphere enthalpy disagrees with its phase fields.');
end

% Buoyancy, Darcy mobility and viscosity ratios in the Stokes system.
Ra = rho_ice*gravity*1.6e-4*length_m^3*delta_T/(options.eta_0*thermal_diffusivity);
gravity_head = length_m^3*rho_ice*gravity/(options.eta_0*thermal_diffusivity);
darcy_scale = options.eta_0*options.kc/(1e-3*length_m^2);
activation = options.E_a/8.314/T_melt;
intrinsic_viscosity = @(T,phi) max(exp(activation*(T_melt./(delta_T.*T+T_ref)-1)) ...
    .*exp(-45*phi),1e-5);
shear_viscosity = @(T,phi) max(exp(activation*(T_melt./(delta_T.*T+T_ref)-1).*(1-phi)) ...
    .*exp(-45*phi),1e-5);
permeability_exponent = 3;
if is_wave
    intrinsic_viscosity = @(T,~) ones(size(T));
    shear_viscosity = @(~,phi) 1-phi;
    permeability_exponent = 2;
end

max_steps = options.max_steps;
if options.final_years == 0
    max_steps = 0;
end
time_years = zeros(max_steps+1,1);
flow_time_years = NaN;
v_s = []; v_f = []; q_darcy = []; pressure_head = [];
completed_steps = 0;
melt_budget = [];
if fixed_surface
    melt_budget = europa_melt_budget([],phi,cells,length_m,0,0,[]);
end

if max_steps > 0
    [div_stress,strain_rate,D,G,I,Gzz] = build_stokes_ops_cyl(Grid);
    [zz_rows,~] = find(Gzz > 0);
    material_walls = [cells.dof_f_xmin; cells.dof_f_xmax; cells.dof_f_ymin; cells.dof_f_ymax];
    % Free slip pins the normal velocity. One additional constraint fixes the head gauge.
    flow_bc.dof_dir = [Grid.x.dof_xmax; Grid.x.dof_xmin; ...
        Grid.x.N+Grid.y.dof_ymin; Grid.x.N+Grid.y.dof_ymax; cells.Nf+1];
    flow_bc.g = zeros(size(flow_bc.dof_dir));
    [B_flow,N_flow] = build_bnd(flow_bc,Grid,I);
    I_heat = speye(cells.N);
    thermal_bc = heat_boundaries(cells,fixed_surface,(initial.surface_K-T_ref)/delta_T, ...
        options.basal_heat_flux);
    [B_heat,N_heat,heat_source] = build_bnd(thermal_bc,cells,I_heat);
end

for step = 1:max_steps
    flow_time_years = time_years(step);
    [T,phi] = enthMelt(H,latent_enthalpy,ice_temperature,melt_fraction,water_temperature);
    H = enthalpy(T,phi);
    T_grid = reshape(T,cells.Ny,cells.Nx);
    phi_grid = reshape(phi,cells.Ny,cells.Nx);

    % Compute buoyancy on vertical faces, then assemble the coupled flow solve.
    T_face = diag(comp_mean(T_grid,1,1,cells));
    phi_face = diag(comp_mean(phi_grid,1,1,cells));
    vertical_faces = cells.Nfx+1:cells.Nf;
    thermal_force = -Ra*min(T_face(vertical_faces),1);
    melt_force = phi_face(vertical_faces)*rho_ice*(rho_water/rho_ice-1) ...
        *(gravity*length_m^3/(options.eta_0*thermal_diffusivity));
    vertical_force = thermal_force + melt_force ...
        - gravity_head*(rho_water/rho_ice)*ones(cells.Nfy,1) + (gravity_head+Ra);

    mu = barrViscPhase(at_strain_points(T_grid,Grid,zz_rows), ...
        at_strain_points(phi_grid,Grid,zz_rows),shear_viscosity);
    mu(isnan(mu)) = 0; % The four outer corners have no shear stencil.
    compaction = ((1-phi)./(phi+1e-5) - 2/3*(1-phi)).*intrinsic_viscosity(T,phi);
    shear_matrix = spdiags(mu,0,numel(mu),numel(mu));
    compaction_matrix = spdiags(compaction,0,cells.N,cells.N);
    mobility = comp_mean(phi_grid.^permeability_exponent,-1,1,cells);
    mobility(material_walls,:) = 0;
    L = [div_stress*2*shear_matrix*strain_rate + G*compaction_matrix*D,  -G; ...
         D,                                                            -D*darcy_scale*mobility*G];
    forcing = [zeros(cells.Nfx,1); vertical_force; zeros(cells.N,1)];
    u = solve_lbvp(L,forcing,B_flow,flow_bc.g,N_flow);
    v_s = u(1:cells.Nf);
    pressure_head = u(cells.Nf+1:end);
    head_gradient = G*pressure_head;
    q_darcy = -darcy_scale*mobility*head_gradient;
    v_f = v_s - darcy_scale*comp_mean(phi_grid.^(permeability_exponent-1),-1,1,cells)*head_gradient;

    % Limit the explicit energy step by conduction and by both phase speeds.
    conductivity = (phi*k_water + (1-phi).*k_ice)/k_ice;
    % The research model gives melt-rich cells near the shell base a high conductivity.
    conductivity(Z(:) < 2/cells.Nx & phi > 0.5) = 100;
    conductivity_face = comp_mean(reshape(conductivity,cells.Ny,cells.Nx),-1,1,cells);
    conduction_dt = 0.4/(max(diag(conductivity_face))*(1/cells.dx^2+1/cells.dy^2));
    solid_speed = max(abs(v_s));
    water_speed = max(abs(v_f));
    advection_dt = 0.5*min([cells.dx/solid_speed,cells.dy/solid_speed, ...
        cells.dx/water_speed,cells.dy/water_speed]);
    remaining_dt = (options.final_years-flow_time_years)*seconds_per_year/time_s;
    dt = min([conduction_dt,advection_dt,remaining_dt]);
    assert(all(isfinite([u;v_f;q_darcy;dt])) && dt > 0,'Invalid flow or time step at step %d.',step);

    % The original effective-velocity scheme upwinds H with the solid flow
    % and H divided by the effective melt fraction with the Darcy flux.
    effective_melt = (1-phi).*((T-1)/latent_enthalpy) + phi;
    inverse_melt = zeros(cells.N,1);
    nonzero = effective_melt ~= 0;
    inverse_melt(nonzero) = 1./effective_melt(nonzero);
    % At zero effective melt the cell is dry, so harmonic Darcy mobility vanishes.
    solid_advection = flux_upwind(v_s,cells);
    darcy_advection = flux_upwind(q_darcy,cells)*spdiags(inverse_melt,0,cells.N,cells.N);
    advective_heat = (solid_advection+darcy_advection)*H;
    rhs = H - dt*(D*advective_heat) - dt*(-D*conductivity_face*G)*T + dt*heat_source;
    H = solve_lbvp(I_heat,rhs,B_heat,thermal_bc.g,N_heat);
    [T,phi] = enthMelt(H,latent_enthalpy,ice_temperature,melt_fraction,water_temperature);
    H = enthalpy(T,phi);
    assert(all(isfinite([T;phi;H])) && all(T*delta_T+T_ref > 0), ...
        'Invalid phase state at step %d.',step);

    time_years(step+1) = min(options.final_years,flow_time_years + dt*time_s/seconds_per_year);
    if dt == remaining_dt
        time_years(step+1) = options.final_years;
    end
    if fixed_surface
        liquid_flux = flux_upwind(v_s,cells)*reshape(phi_grid,[],1) + q_darcy;
        melt_budget = europa_melt_budget(melt_budget,phi,cells,length_m,time_years(step+1),dt,liquid_flux);
    end
    completed_steps = step;
    if time_years(step+1) == options.final_years
        break
    end
end

result.case_key = case_key;
result.completed_steps = completed_steps;
result.time_years = time_years(1:completed_steps+1);
result.flow_time_years = flow_time_years;
result.length_scale_m = length_m;
result.temperature_reference_K = T_ref;
result.temperature_scale_K = delta_T;
result.thermal_diffusivity_m2_s = thermal_diffusivity;
result.kc = options.kc;
result.permeability_exponent = permeability_exponent;
result.final_state = struct('Grid',Grid,'H',H,'T_dimensionless',T, ...
    'temperature_K',T*delta_T+T_ref,'phi',phi,'v_s_dimensionless',v_s, ...
    'v_f_dimensionless',v_f,'q_r_dimensionless',q_darcy,'p_head_dimensionless',pressure_head);
result.melt_budget = melt_budget;
end

function initial = setup_case(case_key,options)
data_dir = fullfile(fileparts(mfilename('fullpath')),'src','data');
initial = struct('length_m',10e3,'reference_K',100,'surface_K',100, ...
    'rho_ice',920,'gravity',1.315);
switch case_key
    case 'impact_melt_europa'
        switch options.fn
            case {'03321','03800','04304'}, initial.length_m = 10e3;
            case {'03314','03402','03400'}, initial.length_m = 20e3;
            case {'03313','03701'},         initial.length_m = 30e3;
            case '03330',                  initial.length_m = 40e3;
            otherwise, error('Unknown Europa impact ID: %s.',options.fn);
        end
        data = load(fullfile(data_dir,'europa',['ic' options.fn '_100.mat']),'T','phi');
        grid = struct('xmin',0,'xmax',2,'Nx',100,'ymin',-0.2,'ymax',1,'Ny',120,'geom','cylindrical_rz');
        initial.Grid = build_stokes_grid_cyl(grid);
        initial.T = [ones(20,100); reshape((data.T-100)/173,100,100)];
        initial.phi = [zeros(20,100); reshape(data.phi,100,100)];
        z = initial.Grid.p.yc;
        initial.phi(z >= 0 & z < 0.25,:) = 0;

    case 'impact_melt_titan'
        initial.length_m = 20e3;
        initial.gravity = 1.352;
        initial.reference_K = 94;
        initial.surface_K = 94;
        temperature = importdata(fullfile(data_dir,'titan','hc10_temp_t0.dat'));
        melt = importdata(fullfile(data_dir,'titan','hc10_melt_t0.dat'));
        [r,z] = meshgrid(linspace(0,20,50),linspace(0,60,150)); % Input coordinates in km.
        T = griddata(temperature(:,1),temperature(:,2),temperature(:,3),r,z);
        phi = griddata(melt(:,1),melt(:,2),melt(:,3),r,z)/100;
        T(isnan(T)) = 94;
        phi(phi < 0 | isnan(phi)) = 0;
        grid = struct('xmin',0,'xmax',1,'Nx',50,'ymin',-3/5,'ymax',3,'Ny',180,'geom','cylindrical_rz');
        initial.Grid = build_stokes_grid_cyl(grid);
        initial.T = [ones(30,50); (T-94)/179];
        initial.phi = [zeros(30,50); phi];

    case 'porosity_wave'
        background_melt = 1e-3;
        compaction_length = sqrt(options.kc*background_melt^2*options.eta_0/(background_melt*1e-3));
        initial.length_m = 128*compaction_length;
        initial.rho_ice = 917;
        initial.gravity = 9.81;
        grid = struct('xmin',0,'xmax',32*compaction_length/initial.length_m,'Nx',256, ...
            'ymin',0,'ymax',128*compaction_length/initial.length_m,'Ny',1024,'geom','cartesian');
        initial.Grid = build_stokes_grid(grid);
        samples = readmatrix(fullfile(data_dir,'porosity_wave','phi_5.csv'));
        wave = reshape(mean(reshape(samples,2,[]),1),grid.Nx,grid.Nx);
        initial.T = ones(grid.Ny,grid.Nx);
        initial.phi = background_melt*initial.T;
        first_row = find(initial.Grid.p.yc > grid.ymax-40*compaction_length/initial.length_m,1);
        initial.phi(first_row:first_row+grid.Nx-1,:) = background_melt*wave;

    case 'centered_water'
        grid = struct('xmin',0,'xmax',2,'Nx',100,'ymin',-0.2,'ymax',1,'Ny',120,'geom','cartesian');
        initial.Grid = build_stokes_grid_cyl(grid);
        [x,z] = meshgrid(initial.Grid.p.xc,initial.Grid.p.yc);
        initial.T = ones(size(x));
        initial.phi = double(z > 0.4 & x > 0.5 & x < 1.5);

    case 'controlled_sphere'
        sphere = load_controlled_sphere_initial_condition(options.controlled_case_id, ...
            char(options.initial_condition_file));
        assert(sphere.temperature_reference_K == 100 && sphere.temperature_scale_K == 173 ...
            && sphere.melting_temperature_K == 273,'Unexpected temperature scales in the saved sphere.');
        initial.Grid = sphere.Grid;
        initial.length_m = sphere.length_scale_m;
        initial.gravity = 1.352;
        initial.surface_K = sphere.ice_temperature_K;
        initial.T = sphere.T;
        initial.phi = sphere.phi;
        initial.H = sphere.H;
end
end

function values = at_strain_points(field,Grid,zz_rows)
% Normal strain uses cell centers. Shear strain uses the staggered corners.
xx = zeros(Grid.x.Nfx,1);
zz = zeros(Grid.y.Nfy,1);
xx(Grid.x.Ny+Grid.p.dof) = field(:);
zz(zz_rows) = field(:);
values = [xx; zz; comp_mean_corners(field,-1,Grid.p)];
end

function bc = heat_boundaries(cells,fixed_surface,surface_temperature,basal_flux)
bc.dof_dir = [];
bc.g = [];
bc.dof_neu = [cells.dof_xmin; cells.dof_xmax; cells.dof_ymin];
bc.dof_f_neu = [cells.dof_f_xmin; cells.dof_f_xmax; cells.dof_f_ymin];
bc.qb = [zeros(size(cells.dof_xmin)); zeros(size(cells.dof_xmax)); ...
    basal_flux*ones(size(cells.dof_ymin))];
if fixed_surface
    bc.dof_dir = cells.dof_ymax;
    bc.g = (surface_temperature-1)*ones(size(bc.dof_dir));
else
    bc.dof_neu = [bc.dof_neu; cells.dof_ymax];
    bc.dof_f_neu = [bc.dof_f_neu; cells.dof_f_ymax];
    bc.qb = [bc.qb; zeros(size(cells.dof_ymax))];
end
end
