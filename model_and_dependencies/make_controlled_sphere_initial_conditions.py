"""Create eight volume-preserving, phase-consistent spherical initial states.

Run from any directory with Python, NumPy, SciPy, and Matplotlib installed.
This prepares initial conditions and figures only; it never runs the solver.
"""
from pathlib import Path
import csv
import hashlib
import json
import zipfile

import numpy as np
from scipy.integrate import quad
from scipy.io import loadmat, savemat
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Circle, Patch

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'Output/controlled_sphere_initial_conditions_8_cases'
SPACING_M = 250.  # Pilot resolution, shared by all eight cases.
DOMAIN_RADIUS_M = 20000.
BLOB_LOWER_DEPTH_M = 8800.
LOWER_FRACTION = .2
TM = 273.
TREF = 100.
DT = TM-TREF
RHO_I, RHO_W = 920., 1000.
CP_I, CP_W, LATENT = 185.+7.037*TM, 4186., 334000.
MIX = RHO_W*LATENT/(RHO_I*CP_I*DT)
SCALE_M = 20000.  # Common nondimensional length scale across all eight cases.
CASES = [
    ('base',          'none',        232.33, -20., 50.),
    ('volume_100',    'volume',      100.,   -20., 50.),
    ('volume_50',     'volume',       50.,   -20., 50.),
    ('volume_10',     'volume',       10.,   -20., 50.),
    ('temperature_m10','temperature',232.33, -10., 50.),
    ('temperature_0','temperature', 232.33,   0., 50.),
    ('shell_100',     'shell',       232.33, -20.,100.),
    ('shell_150',     'shell',       232.33, -20.,150.),
]
INK, MUTED = '#193442', '#536c7b'
TEMP_MAP = plt.get_cmap('cividis')
PHI_MAP = LinearSegmentedColormap.from_list('melt',['#f2f6f8','#117c9b'])
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,
    'text.color':INK,'axes.labelcolor':INK,'xtick.color':INK,'ytick.color':INK,
    'axes.edgecolor':'#79919f','svg.fonttype':'none'})


def clipped_sphere_integral(a,dlo,dhi,radius,center):
    """Integrate the sphere area inside a cylinder, divided by pi, in a slab."""
    if a<=0:return 0.
    x0,x1=dlo-center,dhi-center
    points=[-radius,radius]
    if a<radius:
        cap=np.sqrt(radius*radius-a*a)
        points.extend([-cap,cap])
    cuts=sorted(set([x0,x1]+[float(x) for x in points if x0<x<x1]))
    result=0.
    for lo,hi in zip(cuts[:-1],cuts[1:]):
        q=radius*radius-((lo+hi)/2)**2
        if q<=0:continue
        if q>=a*a:result+=a*a*(hi-lo)
        else:result+=radius*radius*(hi-lo)-(hi**3-lo**3)/3
    return result


def recover_phases(H):
    T=np.empty_like(H);phi=np.empty_like(H)
    ice=H<=0;water=H>=MIX;mixture=~(ice|water)
    T[ice]=TM+DT*H[ice];phi[ice]=0.
    T[mixture]=TM;phi[mixture]=H[mixture]/MIX
    T[water]=TREF+DT*(H[water]*(RHO_I*CP_I)/(RHO_W*CP_W)
                                    -LATENT/(DT*CP_W)+1)
    phi[water]=1.
    return T,phi


def build_case(case):
    case_id,varied,volume_km3,ice_offset,shell_km=case
    shell=shell_km*1000;lower=LOWER_FRACTION*shell
    radius=(3*volume_km3*1e9/(4*np.pi))**(1/3)
    center_depth=BLOB_LOWER_DEPTH_M-radius
    center_z=shell-center_depth
    nr=round(DOMAIN_RADIUS_M/SPACING_M)
    nz=round((shell+lower)/SPACING_M)
    rf=np.linspace(0,DOMAIN_RADIUS_M,nr+1)
    zf=np.linspace(-lower,shell,nz+1)
    r=(rf[:-1]+rf[1:])/2;z=(zf[:-1]+zf[1:])/2
    volumes=np.diff(zf)[:,None]*np.pi*np.diff(rf**2)[None,:]
    phi=np.zeros((nz,nr))
    rows=np.flatnonzero((zf[:-1]<center_z+radius)&(zf[1:]>center_z-radius))
    for j in np.flatnonzero(rf[:-1]<radius):
        for i in rows:
            dlo,dhi=shell-zf[i+1],shell-zf[i]
            volume=np.pi*(clipped_sphere_integral(rf[j+1],dlo,dhi,radius,center_depth)
                          -clipped_sphere_integral(rf[j],dlo,dhi,radius,center_depth))
            phi[i,j]=volume/volumes[i,j]
    assert phi.min()>-1e-9 and phi.max()<1+1e-9
    phi=np.clip(phi,0,1)
    # Snap numerical roundoff only; the analytic sphere's volume remains exact.
    phi[phi<1e-13]=0;phi[phi>1-1e-12]=1
    temperature=np.full_like(phi,TM+ice_offset)
    temperature[z<0,:]=TM
    temperature[phi>0]=TM
    # Mixed boundary cells use the model's equilibrium T_m and exact liquid
    # fraction. Only fully solid shell cells have the cold ambient temperature.
    ndT=(temperature-TREF)/DT
    H=(1-phi)*(ndT-1)+phi*RHO_W/(RHO_I*CP_I*DT)*(LATENT+CP_W*(temperature-TM))
    recovered_T,recovered_phi=recover_phases(H)
    melt_volume=float(np.sum(phi*volumes))
    phi_error=float(np.max(np.abs(recovered_phi-phi)))
    temperature_error=float(np.max(np.abs(recovered_T-temperature)))
    independent=quad(lambda rr:4*np.pi*rr*np.sqrt(radius*radius-rr*rr),0,radius,
                     epsabs=.001,epsrel=1e-12)[0]
    interface=(phi>0)&(phi<1)
    initial=dict(case_id=case_id,varied_parameter=varied,step=0.,time_years=0.,
        Gridp=dict(xmin=0.,xmax=DOMAIN_RADIUS_M/SCALE_M,Nx=float(nr),
                   ymin=-lower/SCALE_M,ymax=shell/SCALE_M,Ny=float(nz),geom='cylindrical_rz'),
        length_scale_m=SCALE_M,temperature_reference_K=TREF,temperature_scale_K=DT,
        melting_temperature_K=TM,
        material=dict(rho_i_kg_m3=RHO_I,rho_w_kg_m3=RHO_W,
                      cp_i_J_kgK=CP_I,cp_w_J_kgK=CP_W,latent_heat_J_kg=LATENT),
        phi=phi.reshape(-1,1,order='F'),T=ndT.reshape(-1,1,order='F'),
        H=H.reshape(-1,1,order='F'),temperature_K=temperature.reshape(-1,1,order='F'),
        radius_m=r[:,None],elevation_m=z[:,None],
        radius_faces_m=rf[:,None],elevation_faces_m=zf[:,None],
        cell_volume_m3=volumes.reshape(-1,1,order='F'),
        shell_thickness_m=shell,lower_layer_thickness_m=lower,
        domain_radius_m=DOMAIN_RADIUS_M,grid_spacing_m=SPACING_M,
        melt_volume_target_m3=volume_km3*1e9,melt_volume_integrated_m3=melt_volume,
        blob_radius_m=radius,blob_center_depth_m=center_depth,blob_center_elevation_m=center_z,
        blob_lower_edge_depth_m=BLOB_LOWER_DEPTH_M,initial_basal_gap_m=shell-BLOB_LOWER_DEPTH_M,
        ice_temperature_offset_K=ice_offset,ice_temperature_K=TM+ice_offset,
        interface_cell_count=float(np.count_nonzero(interface)),
        interface_treatment='Exact spherical liquid-volume fractions; mixed cells at T_m.',
        phase_recovery_max_phi_error=phi_error,phase_recovery_max_temperature_error_K=temperature_error)
    report=dict(case_id=case_id,varied_parameter=varied,melt_volume_km3=volume_km3,
        ice_temperature_offset_C=ice_offset,ice_temperature_K=TM+ice_offset,
        ice_shell_km=shell_km,lower_layer_km=lower/1000,total_depth_km=(shell+lower)/1000,
        domain_radius_km=DOMAIN_RADIUS_M/1000,blob_radius_km=radius/1000,
        center_depth_km=center_depth/1000,upper_edge_depth_km=(center_depth-radius)/1000,
        lower_edge_depth_km=BLOB_LOWER_DEPTH_M/1000,basal_gap_km=(shell-BLOB_LOWER_DEPTH_M)/1000,
        radial_cells=nr,vertical_cells=nz,grid_spacing_m=SPACING_M,
        integrated_melt_volume_km3=melt_volume/1e9,
        volume_error_km3=abs(melt_volume-volume_km3*1e9)/1e9,
        independent_volume_error_km3=abs(independent-volume_km3*1e9)/1e9,
        phase_recovery_phi_error=phi_error,phase_recovery_T_error_K=temperature_error,
        interface_cells=int(interface.sum()),
        interface_solid_warming_relative_to_sharp_sphere_J=float(np.sum((1-phi[interface])*RHO_I*CP_I*(-ice_offset)*volumes[interface])))
    assert report['upper_edge_depth_km']>0
    assert report['volume_error_km3']<1e-8
    assert phi_error<1e-12 and temperature_error<1e-10
    assert np.all(phi[z<0]==0) and np.all(temperature[z<0]==TM)
    assert np.all(temperature[(z[:,None]>=0)&(phi==0)]==TM+ice_offset)
    assert np.all(temperature[phi>0]==TM)
    assert abs(volumes.sum()-np.pi*DOMAIN_RADIUS_M**2*(shell+lower))<1e-10*volumes.sum()
    return initial,report


def unpack(initial):
    nz=int(initial['Gridp']['Ny']);nr=int(initial['Gridp']['Nx'])
    P=initial['phi'].reshape((nz,nr),order='F')
    T=initial['temperature_K'].reshape((nz,nr),order='F')-TM
    r=initial['radius_m'].ravel()/1000;z=initial['elevation_m'].ravel()/1000
    return r,z,P,T


def draw_field(ax,initial,kind,zoom=False):
    r,z,P,T=unpack(initial)
    data=P if kind=='phi' else T
    reflected=np.concatenate([data[:,::-1],data],axis=1)
    shell=initial['shell_thickness_m']/1000
    lower=initial['lower_layer_thickness_m']/1000
    ax.imshow(reflected[::-1],extent=(-20,20,shell+lower,0),origin='upper',
              interpolation='nearest',cmap=PHI_MAP if kind=='phi' else TEMP_MAP,
              vmin=0 if kind=='phi' else -20,vmax=1 if kind=='phi' else 0,aspect='equal')
    ax.add_patch(Circle((0,initial['blob_center_depth_m']/1000),initial['blob_radius_m']/1000,
                       fill=False,edgecolor='#23424f',lw=.65,linestyle='--'))
    if not zoom:ax.axhline(shell,color='#425b69',lw=1,ls=(0,(5,3)))
    xmax,dmax=(6,12) if zoom else (20,shell+lower)
    ax.set(xlim=(-xmax,xmax),ylim=(dmax,0))
    ax.set_xticks([-xmax,0,xmax])
    ax.tick_params(labelsize=9,length=3,pad=2)
    return ax


def individual_plot(initial,report):
    total=report['total_depth_km']
    mapw=3.;maph=mapw*total/40
    fw=8.4;fh=maph+2.4
    fig=plt.figure(figsize=(fw,fh),facecolor='white')
    title=report['case_id'].replace('_',' ')
    fig.text(.09,1-.20/fh,f'{title} · initial condition',size=16,weight='bold',va='top')
    fig.text(.09,1-.55/fh,
        f'V = {report["melt_volume_km3"]:g} km³ · ice {report["ice_temperature_offset_C"]:g}°C · shell {report["ice_shell_km"]:g} km · lower layer {report["lower_layer_km"]:g} km',
        size=10.5,color=MUTED,va='top')
    for col,kind in enumerate(['temperature','phi']):
        ax=fig.add_axes([(.75+3.85*col)/fw,1.35/fh,mapw/fw,maph/fh])
        draw_field(ax,initial,kind)
        ax.set_title('Temperature' if kind=='temperature' else 'Melt fraction',size=12,pad=9)
        ax.set_xlabel('Signed radius [km]')
        if col==0:ax.set_ylabel('Depth below surface [km]')
        ax.set_yticks([0,report['ice_shell_km']/2,report['ice_shell_km'],total])
        cax=fig.add_axes([(.75+3.85*col)/fw,.60/fh,mapw/fw,.09/fh])
        cb=fig.colorbar(ScalarMappable(norm=Normalize(-20,0) if col==0 else Normalize(0,1),
                                    cmap=TEMP_MAP if col==0 else PHI_MAP),cax=cax,orientation='horizontal')
        cb.set_ticks([-20,-10,0] if col==0 else [0,.5,1])
        cb.ax.tick_params(labelsize=9,length=2)
        cb.set_label('T − Tₘ [°C]' if col==0 else 'φ',size=10,labelpad=2)
    fig.text(.09,.10/fh,'Radius 20 km; reflected r–z fields. Tₘ = 273 K. Lower layer: φ = 0, T = Tₘ. No time advancement.',
             size=8.5,color=MUTED)
    for ext in ['png','svg']:fig.savefig(OUT/'figures'/f'{report["case_id"]}.{ext}',dpi=180,facecolor='white')
    plt.close(fig)


def comparison_zoom(states,reports):
    fw,fh=17.6,7.5
    fig=plt.figure(figsize=(fw,fh),facecolor='white')
    fig.text(.045,.966,'Eight initial conditions · one parameter changed at a time',size=18,weight='bold')
    fig.text(.045,.932,f'Upper 12 km, enlarged · radius 20 km · {SPACING_M:g} m grid · sphere lower edge at 8.8 km · V in km³; H in km',
             size=11,color=MUTED)
    for index,(initial,report) in enumerate(zip(states,reports)):
        row,col=divmod(index,4)
        x=.046+col*.240;y=.545-row*.376
        short=['Base','Volume: 100','Volume: 50','Volume: 10','Temperature: −10','Temperature: 0','Shell: 100','Shell: 150'][index]
        fig.text(x,y+.305,f'{index+1:02d}  {short}',size=12,weight='bold')
        fig.text(x,y+.277,f'V {report["melt_volume_km3"]:g} · H {report["ice_shell_km"]:g} · ice {report["ice_temperature_offset_C"]:g}°C',
                 size=9.5,color=MUTED)
        for field_index,kind in enumerate(['temperature','phi']):
            ax=fig.add_axes([x+field_index*.114,y-.010,.100,.235])
            draw_field(ax,initial,kind,zoom=True)
            ax.set_title('Temperature' if field_index==0 else 'Melt fraction',size=9.5,pad=5)
            ax.set_yticks([0,4,8,12])
            if field_index==0:ax.set_ylabel('Depth [km]',size=9)
            else:ax.set_yticklabels([])
            if row==1:ax.set_xlabel('Radius [km]',size=9)
            else:ax.set_xticklabels([])
    for left,cmap,norm,label,ticks in [(.095,TEMP_MAP,Normalize(-20,0),'Temperature relative to Tₘ [°C]',[-20,-10,0]),
                                      (.575,PHI_MAP,Normalize(0,1),'Melt fraction φ',[0,.5,1])]:
        cax=fig.add_axes([left,.075,.33,.014])
        cb=fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=cax,orientation='horizontal')
        cb.set_ticks(ticks);cb.set_label(label,size=10,labelpad=2)
    fig.text(.045,.012,'Tₘ = 273 K. Dashed circles mark analytic sphere boundaries. Partial boundary cells are at Tₘ; fully solid shell cells have the selected ice temperature.',
             size=9,color=MUTED)
    for ext in ['png','svg']:fig.savefig(OUT/f'initial_conditions_overview.{ext}',dpi=200,facecolor='white')
    plt.close(fig)


def column_overview(states,reports):
    # The common uniform grid gives every central column the same depth axis.
    max_depth=max(c['total_depth_km'] for c in reports)
    depth=np.arange(SPACING_M/2000,max_depth,SPACING_M/1000)
    fields=[np.ma.array(np.zeros((len(depth),len(states))),
                        mask=np.ones((len(depth),len(states)),dtype=bool)) for _ in range(2)]
    for k,initial in enumerate(states):
        _,z,P,T=unpack(initial);n=len(z)
        fields[0][:n,k]=T[::-1,0];fields[1][:n,k]=P[::-1,0]
    fig,axes=plt.subplots(1,2,figsize=(13.5,9.5),sharey=True)
    fig.subplots_adjust(left=.075,right=.975,bottom=.17,top=.89,wspace=.16)
    fig.suptitle('Full-depth initial central columns · all eight cases',x=.075,ha='left',size=17,weight='bold')
    labels=[f'{k+1:02d}\n{c[0].replace("temperature","temp").replace("_"," ")}' for k,c in enumerate(CASES)]
    for k,(ax,data,cmap,norm,title) in enumerate(zip(axes,fields,[TEMP_MAP,PHI_MAP],
            [Normalize(-20,0),Normalize(0,1)],['Temperature','Melt fraction'])):
        cm=cmap.copy();cm.set_bad('#e4eaee')
        im=ax.imshow(data,extent=(-.5,7.5,max_depth,0),origin='upper',aspect='auto',
                     interpolation='nearest',cmap=cm,norm=norm)
        ax.set_xticks(range(8));ax.set_xticklabels(labels,rotation=65,ha='right',fontsize=9)
        ax.set_yticks([0,25,50,60,100,120,150,180])
        ax.set_title(title,size=13,pad=12)
        for j,c in enumerate(reports):
            ax.plot([j-.45,j+.45],[c['ice_shell_km']]*2,color='#536d7b',lw=1,ls='--')
            ax.plot([j-.45,j+.45],[c['total_depth_km']]*2,color='#536d7b',lw=1)
        cb=fig.colorbar(im,ax=ax,orientation='horizontal',fraction=.035,pad=.20)
        cb.set_ticks([-20,-10,0] if k==0 else [0,.5,1])
        cb.set_label('T − Tₘ [°C]' if k==0 else 'φ')
    axes[0].set_ylabel('Depth below surface [km]')
    fig.text(.075,.025,'Dashed: initial shell base. Solid: domain bottom. Grey: outside that case’s domain. The lower layer is 20% of shell thickness, φ = 0, T = Tₘ.',
             size=9,color=MUTED)
    for ext in ['png','svg']:fig.savefig(OUT/f'full_depth_columns.{ext}',dpi=200,facecolor='white')
    plt.close(fig)


def package_outputs():
    zip_path=OUT/'controlled_sphere_8_initial_conditions.zip'
    with zipfile.ZipFile(zip_path,'w',zipfile.ZIP_DEFLATED) as archive:
        for p in sorted(OUT.rglob('*')):
            if p.is_file() and p!=zip_path and p.suffix not in ['.log']:
                archive.write(p,p.relative_to(OUT))
        archive.write(Path(__file__),'code/'+Path(__file__).name)
        for name in ['load_controlled_sphere_initial_condition.m','verify_controlled_sphere_initial_conditions.m']:
            p=ROOT/'model_and_dependencies'/name
            if p.exists():archive.write(p,'code/'+name)


def main():
    (OUT/'states').mkdir(parents=True,exist_ok=True)
    (OUT/'figures').mkdir(exist_ok=True)
    states=[];reports=[]
    for case in CASES:
        initial,report=build_case(case)
        target=OUT/'states'/f'{case[0]}.mat'
        savemat(target,{'initial':initial},do_compression=True,long_field_names=True)
        saved=loadmat(target,simplify_cells=True)['initial']
        # Validate disk roundtrip, not just the generator's in-memory fields.
        for key in ['phi','T','H','temperature_K','cell_volume_m3']:
            assert np.array_equal(np.asarray(saved[key]).ravel(),np.asarray(initial[key]).ravel())
        report['file']=f'states/{case[0]}.mat'
        report['sha256']=hashlib.sha256(target.read_bytes()).hexdigest()
        states.append(saved);reports.append(report)
        individual_plot(saved,report)
    assert len(states)==8
    base=reports[0]
    keys=['melt_volume_km3','ice_temperature_offset_C','ice_shell_km']
    for row in reports[1:]:
        assert sum(row[key]!=base[key] for key in keys)==1
    for k in [4,5]:
        assert np.array_equal(states[0]['phi'],states[k]['phi'])
    for k in [6,7]:
        nr=reports[0]['radial_cells'];nz=reports[0]['vertical_cells']
        assert np.array_equal(states[k]['phi'].reshape((-1,nr),order='F')[-nz:],
                              states[0]['phi'].reshape((nz,nr),order='F'))
    comparison_zoom(states,reports);column_overview(states,reports)
    with (OUT/'case_conditions.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(reports[0]));w.writeheader();w.writerows(reports)
    manifest=dict(case_count=8,initial_state_only=True,simulation_advanced=False,
        domain_radius_km=20,lower_to_shell_thickness_ratio=.2,
        grid_spacing_m=SPACING_M,grid_role='pilot; resolution independence not yet tested',
        minimum_cells_across_blob_diameter=min(2*r['blob_radius_km']*1000/SPACING_M for r in reports),
        length_scale_m=SCALE_M,temperature_reference_K=TREF,
        melting_temperature_K=TM,fixed_blob_lower_edge_depth_km=8.8,
        interface_treatment='Exact spherical liquid-volume fractions; partial boundary cells at T_m for phase consistency.',
        phase_equilibrium_note='Fully solid shell cells retain prescribed ambient temperature. Partial boundary cells contain temperate ice and liquid.',
        cases=reports)
    (OUT/'manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    verification=dict(case_count=8,grid_spacing_m=SPACING_M,one_parameter_at_a_time_verified=True,
        phase_recovery_verified=True,disk_roundtrip_verified=True,
        temperature_cases_have_identical_melt_geometry=True,
        shell_cases_have_identical_near_surface_melt_geometry=True,
        phase_recovery_method='Python evaluation of the existing enthMelt phase branches.',
        maximum_volume_error_km3=max(r['volume_error_km3'] for r in reports),
        maximum_phase_recovery_phi_error=max(r['phase_recovery_phi_error'] for r in reports),
        maximum_phase_recovery_temperature_error_K=max(r['phase_recovery_T_error_K'] for r in reports),
        simulation_advanced=False)
    (OUT/'verification.json').write_text(json.dumps(verification,indent=2),encoding='utf-8')
    readme=f'''# Eight controlled spherical initial conditions

These are initialized states, not time-dependent simulation results. No flow
solve or transport update has been performed.

The base case uses the Selk **volume**, 232.33 km3, in a fully spherical body.
It is an idealized geometry, rather than the imported Selk impact field.
Its shell is 50 km thick and its ambient ice is 20 K below melting.
Only the volume, ambient temperature, or shell thickness changes in each of the
other seven cases. See case_conditions.csv and manifest.json.

All domains have radius 20 km, {SPACING_M:g}-m radial and vertical cells, and a lower layer
one fifth as thick as the shell. The lower layer starts at phi=0 and T=273 K.
The spherical lower edge is 8.8 km below the surface in every case. Sphere
centres consequently move when volume changes, preserving the same basal gap
within each shell thickness.

This is the reduced pilot grid, with 6.25 times fewer cells than the original
100-m version: 80x240 for a 50-km shell, 80x480 for 100 km, and 80x720 for
150 km. The smallest sphere spans about 10.7 cells across its diameter.
Resolution independence of migration and freezing has not been established.
The original 100-m package is preserved in the parent Output directory as
controlled_sphere_initial_conditions_8_cases_100m_archive.zip.

Temperature labels are offsets from the model melting reference, T_m=273 K:
the nominal -20, -10, 0 C cases use 253, 263, and 273 K. This preserves the
existing solver's melting convention. Liquid and the lower layer start at T_m.

## Files and coordinates

states/*.mat contains one MATLAB struct, initial, per case. The vectors phi, T,
H, and temperature_K follow MATLAB column-major ordering: reshape to
[initial.Gridp.Ny, initial.Gridp.Nx]. Rows ascend in elevation; columns ascend
in radius. The shell base is z=0, surface z=H_shell, and bottom z=-0.2*H_shell.
depth_below_surface = initial.shell_thickness_m - initial.elevation_m.
T and H are nondimensional; temperature_K is dimensional.
The common length scale is 20 km and temperature scale is 173 K about 100 K.
No new boundary conditions or permeability coefficient are prescribed here.

Exact spherical intersections with annular cells preserve each requested melt
volume. Cut cells have intermediate volume-averaged phi. They are set to T_m,
as required by the model's local phase equilibrium. Fully solid shell cells
remain at the selected ambient temperature. This introduces at most a cell-
scale band of temperate solid at the interface; the extra interface sensible
heat is recorded in the manifest. Grid refinement shrinks this band.

Load one case without advancing it:

```matlab
addpath('model_and_dependencies')
s = load_controlled_sphere_initial_condition('base');
P = reshape(s.phi, s.Grid.p.Ny, s.Grid.p.Nx);
TK = reshape(s.temperature_K, size(P));
```

This loader builds only the grid and verifies fields. The production solver
has not been modified to select this new family or launch these cases.

initial_conditions_overview.png enlarges the upper 12 km to show the spheres.
full_depth_columns.png compares the complete central columns. figures/* shows
both full-domain fields separately for each case. All map axes preserve equal
physical radial and vertical scales; full sections are reflected about r=0.

Rebuild with:
python model_and_dependencies/make_controlled_sphere_initial_conditions.py

## Verification

Python volume integration, phase recovery, MAT readback, and one-parameter
checks pass. Native MATLAB verification was not repeated for this generation:
the previous attempt failed at MATLAB startup, before executing the script.
When MATLAB starts normally, run verify_controlled_sphere_initial_conditions.
'''
    (OUT/'README.md').write_text(readme,encoding='utf-8')
    (OUT/'native_matlab_status.json').write_text(json.dumps(dict(
        native_matlab_validation_completed=False,grid_spacing_m=SPACING_M,
        reason='Not repeated for this generation; the preceding attempt displayed Error Starting MATLAB before batch execution.',
        simulation_advanced=False),indent=2),encoding='utf-8')
    package_outputs()
    print(json.dumps(verification,indent=2))
    print(OUT)


if __name__=='__main__':main()
