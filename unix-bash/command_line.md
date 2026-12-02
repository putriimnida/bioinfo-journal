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
