param([Parameter(Mandatory=$true)][string]$SweepDirectory)
# Register an on-demand task under the current Windows user.
$ErrorActionPreference='Stop'
$SweepDirectory=(Resolve-Path -LiteralPath $SweepDirectory).Path
$runner=Join-Path $SweepDirectory 'run_independently.ps1'
if (-not (Test-Path -LiteralPath $runner -PathType Leaf)) {throw 'Independent runner is missing.'}
$queue=Get-Content -LiteralPath (Join-Path $SweepDirectory 'queue.json') -Raw | ConvertFrom-Json
if ($queue.status -ne 'queued') {throw 'Register a new queued sweep only.'}
$taskName='Titan94K-'+(Split-Path -Leaf $SweepDirectory)
$shellPath=(Get-Process -Id $PID).Path
$action=New-ScheduledTaskAction -Execute $shellPath -Argument ('-NoProfile -WindowStyle Hidden -File "'+$runner+'" -SweepDirectory "'+$SweepDirectory+'"') -WorkingDirectory $queue.repo_root
$settings=New-ScheduledTaskSettingsSet -AllowStartIfOnBatteries -DontStopIfGoingOnBatteries -ExecutionTimeLimit ([TimeSpan]::Zero) -StartWhenAvailable -WakeToRun -MultipleInstances IgnoreNew -Priority 7
$identity=[System.Security.Principal.WindowsIdentity]::GetCurrent().Name
$principal=New-ScheduledTaskPrincipal -UserId $identity -LogonType Interactive -RunLevel Limited
Register-ScheduledTask -TaskName $taskName -Action $action -Settings $settings -Principal $principal -Description 'Titan 94 K boundary sweep with stop-on-NaN checks. Independent of Codex; prevents automatic idle sleep.' -ErrorAction Stop | Out-Null
Set-Content -LiteralPath (Join-Path $SweepDirectory 'scheduled_task_name.txt') -Value $taskName -Encoding utf8
Start-ScheduledTask -TaskName $taskName -ErrorAction Stop
Get-ScheduledTask -TaskName $taskName | Select-Object TaskName,State
