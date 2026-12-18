param(
    [double[]]$KcValues = @(1.85e-8,1.85e-9,1.85e-16,1.85e-14,1.85e-12,1.85e-11,1.85e-10,1.85e-7),
    [string]$MatlabPath = 'C:/Program Files/MATLAB/R2022b/bin/matlab.exe',
    [string]$SweepDirectory = '',
    [switch]$PrepareOnly,
    [switch]$ScheduledTask,
    [switch]$Worker
)
# One detached worker runs the Titan cases sequentially from one frozen source.
$ErrorActionPreference = 'Stop'
function Save-Queue($record,[string]$path) {
    $record.updated_local = Get-Date -Format o
    $record | ConvertTo-Json -Depth 12 | Set-Content -LiteralPath ($path+'.partial') -Encoding utf8
    Move-Item -LiteralPath ($path+'.partial') -Destination $path -Force
}
if ($Worker) {
    $queueFile = Join-Path $SweepDirectory 'queue.json'
    $queue = Get-Content -LiteralPath $queueFile -Raw | ConvertFrom-Json
    if ($queue.worker_pid -and $queue.worker_pid -ne $PID -and (Get-Process -Id $queue.worker_pid -ErrorAction SilentlyContinue)) {
        throw 'This queue already has a running worker.'
    }
    $queue.worker_pid = $PID
    $queue.status = 'running'
    Save-Queue $queue $queueFile
    try {
        $provenance = Get-Content -LiteralPath (Join-Path $SweepDirectory 'source_provenance.json') -Raw | ConvertFrom-Json
        foreach ($case in $queue.cases) {
            if ($case.status -ne 'queued') { continue }
            foreach ($file in $provenance.files) {
                $actual = (Get-FileHash -LiteralPath (Join-Path $SweepDirectory $file.path) -Algorithm SHA256).Hash.ToLowerInvariant()
                if ($actual -ne $file.sha256) { throw "Frozen source/input changed: $($file.path)" }
            }
            $case.status = 'starting'
            $case.started_local = Get-Date -Format o
            Save-Queue $queue $queueFile
            $launchFile = $case.launch_file.Replace('\','/').Replace("'","''")
            $arguments = '-batch "run('''+$launchFile+''')"'
            $process = Start-Process -FilePath $queue.matlab_path -ArgumentList $arguments -WorkingDirectory $queue.repo_root -WindowStyle Hidden -PassThru -RedirectStandardOutput (Join-Path $case.output_dir 'matlab_stdout.log') -RedirectStandardError (Join-Path $case.output_dir 'matlab_stderr.log')
            $case.process_id = $process.Id
            $case.status = 'running'
            $case | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath (Join-Path $case.output_dir 'launch.json') -Encoding utf8
            Save-Queue $queue $queueFile
            Set-Content -LiteralPath (Join-Path $queue.repo_root 'tmp/Titan_S3_latest_run.txt') -Value $case.output_dir -Encoding utf8
            # Only the detached worker waits; the chat stays available.
            do { Start-Sleep -Seconds 5; $process.Refresh() } while (-not $process.HasExited)
            $process.WaitForExit()
            $case.exit_code = $process.ExitCode
            $case.finished_local = Get-Date -Format o
            if ((Test-Path -LiteralPath (Join-Path $case.output_dir 'COMPLETE.txt')) -and $case.exit_code -eq 0) {
                $case.status = 'completed'
                $case.summary = Get-Content -LiteralPath (Join-Path $case.output_dir 'summary.json') -Raw | ConvertFrom-Json
            } else {
                $case.status = 'failed'
                Save-Queue $queue $queueFile
                throw "Titan kc=$($case.kc_m2) did not complete; later cases remain queued."
            }
            Save-Queue $queue $queueFile
        }
        $queue.status = 'completed'
        Save-Queue $queue $queueFile
    } catch {
        $queue.status = 'failed'
        $queue.error = $_.ToString()
        Save-Queue $queue $queueFile
        throw
    }
    return
}
$repoRoot = [IO.Path]::GetFullPath((Split-Path -Parent $PSScriptRoot))
if (-not $KcValues.Count -or @($KcValues | Where-Object { $_ -le 0 -or [double]::IsInfinity($_) -or [double]::IsNaN($_) }).Count) {
    throw 'Kc values must be finite and positive.'
}
if (@($KcValues | Select-Object -Unique).Count -ne $KcValues.Count) { throw 'Duplicate permeability cases.' }
if (-not (Test-Path -LiteralPath $MatlabPath -PathType Leaf)) { throw 'MATLAB executable not found.' }
$pointer = Join-Path $repoRoot 'tmp/Titan_S3_latest_sweep.txt'
if (Test-Path -LiteralPath $pointer) {
    $previous = Join-Path ((Get-Content -LiteralPath $pointer -Raw).Trim()) 'queue.json'
    if (Test-Path -LiteralPath $previous) {
        $prior = Get-Content -LiteralPath $previous -Raw | ConvertFrom-Json
        if ($prior.status -in @('queued','running') -and $prior.worker_pid -and (Get-Process -Id $prior.worker_pid -ErrorAction SilentlyContinue)) {
            throw 'A Titan sweep worker is already running.'
        }
    }
}
if (-not $SweepDirectory) { $SweepDirectory = Join-Path $repoRoot ('Output/Titan_S3_sweep_'+(Get-Date -Format 'yyyyMMdd_HHmmss')) }
$SweepDirectory = [IO.Path]::GetFullPath($SweepDirectory)
if (Test-Path -LiteralPath $SweepDirectory) { throw 'Choose a fresh sweep directory.' }
$source = Join-Path $repoRoot 'model_and_dependencies'
# Check the full research-options block against Europa, including save triggers.
$europa = (Get-Content -LiteralPath (Join-Path $source 'run_Europa_until_depleted.m') -Raw).Replace("`r`n","`n")
$titan = (Get-Content -LiteralPath (Join-Path $source 'run_Titan_until_depleted.m') -Raw).Replace("`r`n","`n")
$pattern = '(?s)options=struct\(.*?;\nsource_dir='
$europaOptions = [regex]::Match($europa,$pattern).Value
$titanOptions = [regex]::Match($titan,$pattern).Value
if (-not $europaOptions -or $europaOptions -cne $titanOptions) { throw 'Titan research options do not exactly match Europa.' }
$gitSafeRoot = $repoRoot.Replace('\','/')
$commit = & git -c "safe.directory=$gitSafeRoot" -C $repoRoot rev-parse HEAD
if ($LASTEXITCODE -ne 0) { throw 'Cannot record the Git revision.' }
$workingChanges = @(& git -c "safe.directory=$gitSafeRoot" -C $repoRoot status --porcelain)
$frozenSource = Join-Path $SweepDirectory 'runtime/model_and_dependencies'
$frozenInput = Join-Path $SweepDirectory 'runtime/Shigeru_data'
New-Item -ItemType Directory -Path $frozenSource,$frozenInput | Out-Null
$records = @()
$files = @(Get-ChildItem -LiteralPath $source -File -Filter '*.m')
foreach ($file in $files) {
    $target = Join-Path $frozenSource $file.Name
    Copy-Item -LiteralPath $file.FullName -Destination $target
    $hash = (Get-FileHash -LiteralPath $target -Algorithm SHA256).Hash.ToLowerInvariant()
    if ($hash -ne (Get-FileHash -LiteralPath $file.FullName -Algorithm SHA256).Hash.ToLowerInvariant()) { throw "Source copy differs: $($file.Name)" }
    $records += [ordered]@{ path="runtime/model_and_dependencies/$($file.Name)"; sha256=$hash }
}
foreach ($name in @('hc10_melt_t0.dat','hc10_temp_t0.dat')) {
    $original = Join-Path $repoRoot "Shigeru_data/$name"
    $target = Join-Path $frozenInput $name
    Copy-Item -LiteralPath $original -Destination $target
    $hash = (Get-FileHash -LiteralPath $target -Algorithm SHA256).Hash.ToLowerInvariant()
    if ($hash -ne (Get-FileHash -LiteralPath $original -Algorithm SHA256).Hash.ToLowerInvariant()) { throw "Input copy differs: $name" }
    $records += [ordered]@{ path="runtime/Shigeru_data/$name"; sha256=$hash }
}
$provenance = [ordered]@{ git_commit=$commit.Trim(); working_tree_changes=$workingChanges; created_local=(Get-Date -Format o); case_key='impact_melt_titan'; research_options_identical_to_europa=$true; files=$records }
$provenance | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath (Join-Path $SweepDirectory 'source_provenance.json') -Encoding utf8
function Matlab-Literal([string]$value) { return $value.Replace('\','/').Replace("'","''") }
$matlabSource = Matlab-Literal $frozenSource
$cases = @()
foreach ($kc in $KcValues) {
    $label = $kc.ToString('0.000e+00',[Globalization.CultureInfo]::InvariantCulture)
    $caseOut = Join-Path $SweepDirectory "kc_$label"
    New-Item -ItemType Directory -Path $caseOut | Out-Null
    $matlabOut = Matlab-Literal $caseOut
    $matlabKc = $kc.ToString('G17',[Globalization.CultureInfo]::InvariantCulture)
    $launchCode = @"
addpath('$matlabSource','-begin');
assert(strcmp(strrep(which('darcy_stokes_2D_cases'),'\','/'),'$matlabSource/darcy_stokes_2D_cases.m'));
assert(strcmp(strrep(which('run_darcy_stokes_case'),'\','/'),'$matlabSource/run_darcy_stokes_case.m'));
for name={'darcy_stokes_2D_cases.m','run_darcy_stokes_case.m','run_Titan_until_depleted.m','check_titan_finite.m'}
 messages=checkcode(fullfile('$matlabSource',name{1}),'-id');
 assert(~any(strcmp({messages.id},'PARSE')),'Parse error in %s',name{1});
end
try
 o=struct('kc',$matlabKc,'initial_only',true,'save_state_snapshots',true,'output_dir',fullfile('$matlabOut','initial_check'));
 initial=run_darcy_stokes_case('impact_melt_titan',o);
 assert(initial.permeability_exponent==3 && initial.correct_head_reference && initial.use_actual_conductivity_timestep);
 assert(strcmp(initial.Grid.p.geom,'cylindrical_rz') && isequal(initial.mesh,[50 180]));
 assert(initial.gravity_m_s2==1.352 && initial.surface_temperature_K==94);
 assert(initial.temperature_reference_K==94 && initial.temperature_scale_K==179);
 [~,z]=meshgrid(initial.Grid.p.xc,initial.Grid.p.yc);
 assert(all(initial.final_state.phi(z(:)<0)==0));
 assert(all(abs(initial.final_state.T_dimensionless(z(:)<0)*179+94-273)<1e-10));
 assert(abs(initial.initial_shell_melt_m3/1e9-232.33773297246157)<1e-8);
 verification=struct('passed',true,'case_key',initial.case_key,'kc_m2',initial.kc,'nn',3,'mesh',initial.mesh, ...
  'initial_shell_melt_km3',initial.initial_shell_melt_m3/1e9,'executable',which('darcy_stokes_2D_cases'));
 fid=fopen(fullfile('$matlabOut','startup_verification.json'),'w');fprintf(fid,'%s',jsonencode(verification));fclose(fid);
 clear initial;
 run_Titan_until_depleted('$matlabOut',$matlabKc);
catch exception
 fid=fopen(fullfile('$matlabOut','LAUNCH_FAILED.txt'),'w');fprintf(fid,'%s',getReport(exception,'extended','hyperlinks','off'));fclose(fid);
 rethrow(exception)
end
% Plotting is a separate saved-data step with verified streamline provenance.
"@
    $launchFile = Join-Path $caseOut 'start_Titan_S3.m'
    Set-Content -LiteralPath $launchFile -Value $launchCode -Encoding utf8
    $cases += [ordered]@{ kc_m2=$kc; status='queued'; output_dir=$caseOut; launch_file=$launchFile; process_id=$null; started_local=$null; finished_local=$null; exit_code=$null; summary=$null }
}
$queue = [ordered]@{ status='queued'; created_local=(Get-Date -Format o); updated_local=$null; worker_pid=$null; repo_root=$repoRoot; matlab_path=$MatlabPath; case_key='impact_melt_titan'; nn=3; remaining_shell_fraction=0.005; concurrent_simulations=1; research_options_identical_to_europa=$true; cases=$cases; error=$null }
Save-Queue $queue (Join-Path $SweepDirectory 'queue.json')
Copy-Item -LiteralPath $PSCommandPath -Destination (Join-Path $SweepDirectory 'run_queue.ps1')
Copy-Item -LiteralPath (Join-Path $PSScriptRoot 'run_Titan_independently.ps1') -Destination (Join-Path $SweepDirectory 'run_independently.ps1')
Copy-Item -LiteralPath (Join-Path $frozenSource 'preflight_Titan_surface_boundary.m') -Destination (Join-Path $SweepDirectory 'preflight_Titan_surface_boundary.m')
New-Item -ItemType Directory -Path (Join-Path $repoRoot 'tmp') -Force | Out-Null
Set-Content -LiteralPath $pointer -Value $SweepDirectory -Encoding utf8
if (-not $PrepareOnly) {
    if ($ScheduledTask) {
        & (Join-Path $PSScriptRoot 'register_Titan_scheduled_task.ps1') -SweepDirectory $SweepDirectory
    } else {
    $powershellPath = (Get-Process -Id $PID).Path
    $arguments = '-NoProfile -File "'+(Join-Path $SweepDirectory 'run_queue.ps1')+'" -Worker -SweepDirectory "'+$SweepDirectory+'"'
    $worker = Start-Process -FilePath $powershellPath -ArgumentList $arguments -WorkingDirectory $repoRoot -WindowStyle Hidden -PassThru -RedirectStandardOutput (Join-Path $SweepDirectory 'queue_stdout.log') -RedirectStandardError (Join-Path $SweepDirectory 'queue_stderr.log')
    $queue.worker_pid = $worker.Id
    # The worker owns subsequent status writes; do not race it here.
    }
}
[ordered]@{ sweep_dir=$SweepDirectory; queue_file=(Join-Path $SweepDirectory 'queue.json'); kc_values=$KcValues; status='prepared' } | ConvertTo-Json -Compress
