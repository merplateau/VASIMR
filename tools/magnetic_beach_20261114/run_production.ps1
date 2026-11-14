param([int[]]$Cases=@(23,24))
$ErrorActionPreference='Stop';$ProgressPreference='SilentlyContinue'
$r='D:/Projects/VASIMR';$c='D:/Data/resource/magnetic_beach_20261114/production'
if(-not(Test-Path ($c+'/inputs'))){
 if((Get-FileHash ($c+'/inputs.zip')).Hash.ToLowerInvariant() -ne (Get-Content ($c+'/inputs.sha256') -Raw).Trim()){throw 'Archive mismatch'}
 Expand-Archive ($c+'/inputs.zip') ($c+'/inputs')
 $m=Get-Content ($c+'/inputs/input_checks.json') -Raw|ConvertFrom-Json
 if(-not $m.passed){throw 'Input validation failed'}
 foreach($f in $m.files){if((Get-FileHash ($c+'/inputs/'+$f.name)).Hash.ToLowerInvariant() -ne $f.sha256){throw 'Input hash mismatch'}}
 Copy-Item ($c+'/inputs/*.dat') $c;Copy-Item ($c+'/inputs/input_checks.json') $c
 Get-ChildItem $c -Filter '*.dat'|ForEach-Object {$_.IsReadOnly=$true}
}
$commit=git -C $r rev-parse HEAD
if($commit -notlike 'c757fa3*' -or @(git -C $r status --porcelain).Count){throw 'Unexpected code state'}
if((Get-FileHash ($r+'/bin/6.1.33.exe')).Hash.ToLowerInvariant() -ne 'd23b383ca373d21b7a58d347fe475a8556aa05b3319476f5c87130f2f06131fc'){throw 'Executable mismatch'}
foreach($number in $Cases){
 if(@(Get-CimInstance Win32_Process|Where-Object {$_.Name -match '^6\.\d+\..*\.exe$'}).Count){throw 'Another solver is running'}
 $id='6.1.33@'+$number;$nml='D:/Data/nml/'+$id+'.nml';$out='D:/Data/'+$id
 if((Test-Path $nml) -or (Test-Path $out)){throw 'Preserve existing case'}
 $src=$c+'/inputs/'+$id+'.nml';Copy-Item $src $nml;(Get-Item $nml).IsReadOnly=$true
 $resources=@();foreach($line in Get-Content $src){if($line -match "^\s*(b0Dir|kapDir|plasmaLoadDir|quanboFitFile|dev_fdfd_density_snapshot|dev_fdfd_temperature_snapshot|dev_fdfd_velocity_snapshot)\s*=\s*'([^']+)'"){$resources+=@{key=$Matches[1];path=$Matches[2];sha256=(Get-FileHash $Matches[2]).Hash.ToLowerInvariant()}}}
 $resources|ConvertTo-Json -Depth 4|Set-Content ($c+'/'+$id+'_resources.json') -Encoding UTF8
 Get-ChildItem Env:|Where-Object {$_.Name -like 'VASIMR_*'}|ForEach-Object {[Environment]::SetEnvironmentVariable($_.Name,$null,'Process')}
 foreach($x in @{OMP_NUM_THREADS='8';MKL_NUM_THREADS='1';MKL_PARDISO_OOC_MAX_CORE_SIZE='1024';MKL_PARDISO_OOC_MAX_SWAP_SIZE='0';OMP_DYNAMIC='FALSE';MKL_DYNAMIC='FALSE';KMP_BLOCKTIME='0';VASIMR_FIELD_LEFT_PRECONDITIONING='0';VASIMR_PRECONDITIONER_COLD_VARIANCE='1'}.GetEnumerator()){[Environment]::SetEnvironmentVariable($x.Key,$x.Value,'Process')}
 $start=[DateTime]::UtcNow;$log=$c+'/'+$id+'.log'
 @{case=$id;state='running';started_utc=$start;commit=$commit;zero_initial_guess=$true}|ConvertTo-Json|Set-Content ($c+'/status.json') -Encoding UTF8
 Set-Location $r;& $env:ComSpec /d /s /c ('call run1.bat '+$id+' >"'+$log+'" 2>&1')
 $rc=$LASTEXITCODE;Get-Content $log -Tail 20
 if($rc -ne 0){throw ('Solver failed: '+$id)}
 foreach($f in $resources){if((Get-FileHash $f.path).Hash.ToLowerInvariant() -ne $f.sha256){throw 'Frozen resource changed'}}
 if(-not(Test-Path ($out+'/compatible_fields_m'+$(if($number -eq 23){'-1'}else{'1'})+'.bin'))){throw 'No final native fields'}
 @{case=$id;state='finished';seconds=([DateTime]::UtcNow-$start).TotalSeconds;commit=$commit;zero_initial_guess=$true}|ConvertTo-Json|Set-Content ($c+'/'+$id+'_finished.json') -Encoding UTF8
}
@{state='all_finished';cases=$Cases;commit=$commit}|ConvertTo-Json|Set-Content ($c+'/status.json') -Encoding UTF8
