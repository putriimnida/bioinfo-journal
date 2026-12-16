# Bash commands


## Permissions
Give lab mates (same group) read access to a folder and everything inside it:
```bash
chmod -R g+rX /path/to/out
```

- `-R`: apply to all subfolders and files
- `g+r`: group can read
- `X`: group can enter folders (X = only folders, not files)
- Re-run after adding new files, because new files don't inherit it


Check permissions:
```bash
ls -l
```

## sbatch
Add an email address in sbatch script to automatically notify you when a job begins, ends, or fails, so that you don't need to check the Slurm queue status manually.
```bash
#!/bin/bash
#SBATCH --partition=gpu
#SBATCH --account=lab_gpu
#SBATCH --gres=gpu:1
#SBATCH --time=2-00:00:00
#SBATCH --mem=128G
#SBATCH --cpus-per-task=4
#SBATCH -N 1
#SBATCH -o %x-%j.out
#SBATCH --mail-user=your.email@uhn.ca
#SBATCH --mail-type=BEGIN,END,FAIL 
```
Use scontrol to modify a job's time limit, though most of the time it's only doable when it's not running yet. If it is running already, you'll need an admin's permission.
```bash
scontrol update jobid=<job_id> TimeLimit=<new_timelimit>
```

## Partition
### gpu
Use the GPU partition for sbatch jobs when the memory needed is less than 128G (or check the available memory). Although our analysis/tools don’t require a GPU, the GPU partition still helps us run jobs faster because it is less busy and also uses CPUs per task.
And whenever the himem and veryhimem partition queues are busy, try using the GPU partition for an interactive session:
```bash
srun --partition=gpu --account=lab_gpu --gres=gpu:1 --time=05:00:00 --mem=128G --cpus-per-task=4 --pty bash
```

### gpu_short

