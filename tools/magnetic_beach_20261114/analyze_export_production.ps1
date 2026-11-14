param([int[]]$Cases=@(23,24))
$ErrorActionPreference='Stop';$env:OPENBLAS_NUM_THREADS='1';$env:OMP_NUM_THREADS='1'
$c='D:/Data/resource/magnetic_beach_20261114/production';$p='D:/Data/resource/vasimr_hodge_precond_20261113/analysis_runtime/python.exe'
foreach($n in $Cases){
 $id='6.1.33@'+$n
 if(-not(Test-Path ($c+'/'+$id+'_finished.json'))){throw 'Wait for final solver output'}
 $log=$c+'/analysis_'+$n+'.log'
 & $env:ComSpec /d /s /c ('"'+$p+'" "'+$c+'/analyze.py" --case '+$n+' >"'+$log+'" 2>&1')
 $rc=$LASTEXITCODE;Get-Content $log -Tail 35;if($rc -ne 0){throw 'Native field verification failed'}
}
$label=($Cases -join '_');$stage=$c+'/export_'+$label
if(Test-Path $stage){throw 'Preserve previous export'};New-Item -ItemType Directory $stage|Out-Null
foreach($n in $Cases){
 $id='6.1.33@'+$n
 Copy-Item ($c+'/analysis/case'+$n+'*') $stage
 Copy-Item ($c+'/'+$id+'_finished.json') $stage
 Copy-Item ($c+'/'+$id+'_resources.json') $stage
 Copy-Item ('D:/Data/'+$id+'/1input.nml') ($stage+'/'+$id+'.nml')
 Copy-Item ('D:/Data/'+$id+'/compatible_power_m'+$(if($n -eq 23){'-1'}else{'1'})+'.dat') ($stage+'/'+$id+'_power.dat')
}
Copy-Item 'D:/Data/resource/vasimr_axis_restore_20261114/build.json' $stage
@(Get-ChildItem $stage -File|ForEach-Object {@{name=$_.Name;sha256=(Get-FileHash $_.FullName).Hash.ToLowerInvariant()}})|ConvertTo-Json -Depth 4|Set-Content ($stage+'/hashes.json') -Encoding UTF8
$archive=$c+'/results_'+$label+'.zip';Compress-Archive ($stage+'/*') $archive
$hash=(Get-FileHash $archive).Hash.ToLowerInvariant();$hash|Set-Content ($archive+'.sha256') -Encoding ASCII
@{path=$archive;bytes=(Get-Item $archive).Length;sha256=$hash}|ConvertTo-Json
