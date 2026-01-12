# MixtureModel Container Pipeline

## Read here
### Structure
In files you can find all additional files needed for the execution of the pipeline. Genomic coordinate files, CpG island files, ...

The software folder will contain all additional software packages, which are not installed via apt or conda, etc...

Script directory contains all scripts: pipeline, wrapper, WGBS, ...

Container directory contains all final .sif images after a validated testrun.

### Command
bash mixture_model_container.sh -i [input file] -b [basepairs] -n [#states] -o [output folder] -f [output filename] -g [mm10/hg19/hg38] -s [smoothing window] -a [DIR where all container are stored] -r [DIR for mounting to container] -m [broad/narrow] -p [TRUE/FALSE] -t [temporary working dir]

### Untested
There are still some parts of the pipeline which are not tested yet. These are Preprocessing & smoothing in Bssmooth.sif container, the mixture model itself in mixmodel.sif and plotting in mixmodel.sif.
