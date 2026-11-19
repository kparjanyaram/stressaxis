# Refresh the Desktop copy of the StressAxis work from the WSL repository (excludes reads, Salmon outputs and the index).
$dest = Split-Path -Parent $MyInvocation.MyCommand.Path
$destWsl = (wsl.exe wslpath -a "$dest").Trim()
wsl.exe -e bash -lc "cd ~/stressaxis && tar --exclude=./data/raw --exclude=./trim --exclude=./quant --exclude=./.snakemake --exclude=./ref/salmon_idx --exclude='./ref/*.gz' --exclude=./logs/download --exclude=./logs/fastp --exclude=./logs/salmon -cf - . | tar -xf - -C '$destWsl' && echo synced"
Write-Host "Status:"; wsl.exe -e bash -lc "cat ~/stressaxis/logs/progress.tsv"
