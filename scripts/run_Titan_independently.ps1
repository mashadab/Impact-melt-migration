param([string]$SweepDirectory=$PSScriptRoot)
$ErrorActionPreference='Stop'
Add-Type -TypeDefinition @"
using System;
using System.Runtime.InteropServices;
public static class TitanQueueWake {
 [DllImport("kernel32.dll",SetLastError=true)]
 public static extern uint SetThreadExecutionState(uint flags);
}
"@
$wake=[TitanQueueWake]::SetThreadExecutionState(2147483649)
if ($wake -eq 0) {throw 'Cannot request system wakefulness.'}
try {
 [ordered]@{pid=$PID;started_local=(Get-Date -Format o);automatic_system_sleep_prevented=$true;display_sleep_allowed=$true;independent_of_codex=$true} |
 ConvertTo-Json | Set-Content -LiteralPath (Join-Path $SweepDirectory 'independent_worker.json') -Encoding utf8

 $verifiedFile=Join-Path $SweepDirectory 'preflight_verified.json'
 $deadline=(Get-Date).AddMinutes(15)
 if(-not (Test-Path -LiteralPath $verifiedFile)) {
  $queue=Get-Content -LiteralPath (Join-Path $SweepDirectory 'queue.json') -Raw | ConvertFrom-Json
  $literal=$SweepDirectory.Replace([char]92,[char]47).Replace("'","''")
  $batch="addpath('$literal');preflight_Titan_surface_boundary('$literal');"
  $p=Start-Process -FilePath $queue.matlab_path -ArgumentList @('-batch',('"'+$batch+'"')) -WindowStyle Hidden -PassThru -RedirectStandardOutput (Join-Path $SweepDirectory 'preflight_stdout.log') -RedirectStandardError (Join-Path $SweepDirectory 'preflight_stderr.log')
  $p.WaitForExit()
  if($p.ExitCode -ne 0) {throw 'Code preflight failed.'}
 }
 while(-not (Test-Path -LiteralPath $verifiedFile)) {
  if((Get-Date) -gt $deadline) {throw 'Timed out waiting for code preflight.'}
  Start-Sleep -Seconds 2
 }
 $preflight=Get-Content -LiteralPath $verifiedFile -Raw | ConvertFrom-Json
 $queue=Get-Content -LiteralPath (Join-Path $SweepDirectory 'queue.json') -Raw | ConvertFrom-Json
 if(@($preflight.records).Count -ne @($queue.cases).Count) {
  $literal=$SweepDirectory.Replace([char]92,[char]47).Replace("'","''")
  $batch="addpath('$literal');preflight_Titan_surface_boundary('$literal');"
  $process=Start-Process -FilePath $queue.matlab_path -ArgumentList @('-batch',('"'+$batch+'"')) -WindowStyle Hidden -PassThru -RedirectStandardOutput (Join-Path $SweepDirectory 'eight_case_preflight_stdout.log') -RedirectStandardError (Join-Path $SweepDirectory 'eight_case_preflight_stderr.log')
  $process.WaitForExit()
  if($process.ExitCode -ne 0) {throw 'Eight-case code preflight failed.'}
  $preflight=Get-Content -LiteralPath $verifiedFile -Raw | ConvertFrom-Json
 }
 if(-not $preflight.passed -or @($preflight.records).Count -ne @($queue.cases).Count) {throw 'Code preflight is incomplete.'}

 & (Join-Path $SweepDirectory 'run_queue.ps1') -Worker -SweepDirectory $SweepDirectory
 if ($LASTEXITCODE -and $LASTEXITCODE -ne 0) {throw "Queue exit code $LASTEXITCODE"}
} catch {
 $_ | Out-String | Set-Content -LiteralPath (Join-Path $SweepDirectory 'INDEPENDENT_WORKER_FAILED.txt')
 $failure="Titan sweep stopped. No later case will start."
 $eventFile=Get-ChildItem -LiteralPath $SweepDirectory -Recurse -Filter 'NAN_STOP.json' -File | Where-Object { $_.FullName -notlike '*guard_test*' } | Sort-Object LastWriteTime -Descending | Select-Object -First 1
 if($eventFile) {
  $event=Get-Content -LiteralPath $eventFile.FullName -Raw | ConvertFrom-Json
  $failure="Titan stopped after NaN/Inf detection. k0=$($event.kc_m2) m2; step=$($event.step); time=$($event.flow_time_years) years; stage=$($event.stage)."
 }
 $failure | Set-Content -LiteralPath (Join-Path $SweepDirectory 'USER_ALERT.txt') -Encoding utf8
 [void][TitanQueueWake]::SetThreadExecutionState(2147483648)
 try {
  Add-Type -AssemblyName System.Windows.Forms
  [void][System.Windows.Forms.MessageBox]::Show($failure+[Environment]::NewLine+[Environment]::NewLine+$SweepDirectory,'Titan simulation stopped',[System.Windows.Forms.MessageBoxButtons]::OK,[System.Windows.Forms.MessageBoxIcon]::Error)
 } catch {}
 throw
} finally {
 [void][TitanQueueWake]::SetThreadExecutionState(2147483648)
}
