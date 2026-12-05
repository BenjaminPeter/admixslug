# Admixslug

[![Tests](https://github.com/BenjaminPeter/admixslug/actions/workflows/tests.yaml/badge.svg)](https://github.com/BenjaminPeter/admixslug/actions/workflows/tests.yaml)
![PyPI Wheel](https://img.shields.io/pypi/wheel/admixslug?label=pypi)



Admixslug is a genotype likelihood method for contaminated low-coverage nuclear DNA data from
archaic humans. It works by computing a conditional site-frequency spectrum. Outputs of admixslug include contamination estimates and f-statistics.

## Hardware and Software requirements

No special hardware is required.
The package development version is tested on Linux operating systems. The initial version has been tested on Linux - Ubuntu 24.04.4 LTS machines.

All package and version dependencies are listed in pyproject.toml and poetry.lock, and automatically installed with admixslug.

## Installation
Requires `python3.10+`

You can create a conda environment using the .yml file provided (admixslug_env.yml).

```
conda env create --name admixslug_env --file=admixslug_env.yml
conda activate admixslug_env
```
This should take about 3-4 minutes on a desktop computer.

Install latest release of `admixslug` (from pypi):
```
pip install admixslug
```

Or install the latest development version from github (potentially unstable):
```
pip install git+https://github.com/benjaminpeter/admixslug
```
This should take less than 10 seconds on a desktop computer.

## Input files
admixslug requires two input files;

  - a reference file with information from high-quality samples, including the contaminant panel (e.g. tests/data/admixslug_reference_ascertained.csv.xz). This reference file is also ascertained for the sites in the capture design in Skov et al., 2022, and used in our study.
  - a sample file that stores read information for a sample in compact format (e.g. tests/data/FQ.L30MQ25_ontarget.bam, which contains nuclear DNA data from the Forbes' Quarry Neandertal from Gibraltar, and is filtered for a minimum length of 30bp and mapping quality of 25, as well as the sites in the ascertainment).


```
admixslug-bam --bam tests/data/FQ.L30MQ25_ontarget.bam --out tests/data/FQ.L30MQ25_ontarget.in.xz  --ref tests/data/admixslug_reference_ascertained.csv.xz
```
The reference file is created exactly the same way as in admixfrog (https://github.com/benjaminpeter/admixfrog). 
The bamfile contains the reads to be analyzed, and the `--out` flag designates where the input file will be stored. see `admixslug-bam --help` for details.
Note that if the .in.xz file with the same name already exists, the command will not run.

On a desktop computer, this step takes less than a minute.

## Quickstart

The following command runs admixslug on a single sample stored in `tests/data/FQ.L30MQ25_ontarget.in.xz` using the sites from `tests/data/admixslug_reference_ascertained.csv.xz`
and saving the output files in `outputs/FQ.L30MQ25_ontarget`

```
admixslug --infile tests/data/FQ.L30MQ25_ontarget.in.xz \
        --ref tests/data/admixslug_reference_ascertained.csv.xz \
        -o outputs/FQ.L30MQ25_ontarget  \
        --states ALT VIN CHA DEN  \
        --cont-id EUR  \
        --ancestral PAN \
        --ll-tol 0.01  \
        --ptol 0.001   \
        --max-iter 100 \
        --filter-ancestral  \
        --len-bin-size 2000 \
        --jk-resamples 10 \
        --output-jk-sfs \
        --output-fstats
```

On a desktop computer, this should take a little over 1 minute.

The remaining arguments are

  - `--states` : The reference samples or populations to condition the SFS on
  - `--cont-id` : The putative contaminant panel
  - `--ancestral` The ancestral state (these three need to be defined in the
    reference file)
  - `--ll-tol, -ptol`: Convergence criteria in terms of log-likelihood and
    changes in parameter values, respectively
  - `--max-iter` : The maximum number of iterations
  - `--filter-pos` : filter position to be at least x bases apart
  - `--filter-ancestral` : only retain sites with ancestral allele info
  - `--len-bin k `: attempt to bin reads into bins with around k sites. Higher
    numbers of k will result in fewer length-bins for contamination estimation,
    and lower numbers will result in many uncertain estimates
  - `--jk-resamples` : the number of jackknife resamples for standard error
    estimation
  - `--output-jk-sfs`: write a SFS file for each JK resample
  - `--output-fstats`: write all F-stats involving target


## Output
The main outputs are

#### Contamination file
This file, named {out}.cont.xz contains contamination information for different sequence groups
and different categories (sequences with no deamination, sequences with terminal
deamination etc.).

The column "rg" stands for the read group, and shows the name of the library and the status of terminal deamination. 
The column "cont" shows the estimate of present-day human DNA contamination for the read group, and the standard error of this estimate is reported in the "se_cont" column. Subsequently, the confidence interval around the mean estimate can be found in columns "l_cont" and "h_cont". The coulmn n_exact reports the number of sequences in each categorty, and n_sites is the number of total sites. 

```
rg           cont      n_exact  n_sites  se_cont   l_cont    h_cont
D1194_255_0  0.087352  1090     702541   0.017548  0.052958  0.121745
D1243_255_0  0.167939  2624     702541   0.013671  0.141143  0.194735
D1197_0_0    0.010575  774      702541   0.009531  0.000000  0.029257
D1175_255_0  0.134773  494      702541   0.032563  0.070950  0.198597
D1195_255_0  0.128928  575      702541   0.032337  0.065547  0.192309
D1192_255_0  0.098715  745      702541   0.022338  0.054934  0.142497
D1190_255_0  0.112458  550      702541   0.027790  0.057989  0.166927
```

#### SFS file
This file, named {out}.sfs.xz contains info on the estimated SFS

```
sex_chrom  VIN_anc  VIN_der  CHA_anc  CHA_der  ALT_anc  ALT_der  DEN_anc  DEN_der  PAN_anc  PAN_der  F         tau       n_snps  n_reads  n_endo       read_ratio  cont_est  psi        se_tau    l_tau     h_tau     se_F      l_F       h_F
autosome   2        0        2        0        2        0        0        2        1        0        0.000000  0.006242  2077    2114     1967.954712  0.020814    0.069085  0.217160   0.002965  0.000431  0.012054  0.001635  0.000000  0.003205
autosome   0        2        0        2        0        2        2        0        1        0        0.135419  0.976608  1826    1868     1745.510393  0.924518    0.065573  0.182230   0.005431  0.965964  0.987252  0.056133  0.025397  0.245440
autosome   2        0        2        0        1        1        2        0        1        0        0.427106  0.086308  313     319      296.678432   0.087774    0.069974  0.107269   0.017988  0.051051  0.121564  0.453666  0.000000  1.000000
autosome   2        0        2        0        2        0        2        0        1        0        0.000004  0.000776  8656    8852     8260.925029  0.020447    0.066773  0.295383   0.001131  0.000000  0.002993  0.000928  0.000000  0.001822
autosome   2        0        0        2        2        0        2        0        1        0        0.093577  0.143895  134     137      128.006595   0.145985    0.065645  0.175732   0.031388  0.082376  0.205415  0.575827  0.000000  1.000000
autosome   2        0        2        0        2        0        1        1        1        0        0.997398  0.012546  765     796      738.256674   0.040201    0.072542  0.393774   0.005401  0.001960  0.023132  0.008913  0.979929  1.000000

```

Admixslug outputs another file named {out}.jksfs.xz which contains the same information but for each JK resample. This file is important, as it can be used for calculating the F(A|B) statistics, to understand split times between population in that are represented by the Neandertals with  high-coverage genomes, that are used in the reference, and the low-coverage and contaminated target genome.

{out}.jksfs.xz has an additional column at the end, "rep" showing the number of the jackknife replicate.

```
sex_chrom  VIN_anc  VIN_der  CHA_anc  CHA_der  ALT_anc  ALT_der  DEN_anc  DEN_der  PAN_anc  PAN_der  F         tau       n_snps       n_reads  n_endo       read_ratio  cont_est  psi        rep
autosome   2        0        2        0        2        0        0        2        1        0        0.000000  0.006247  2074.000000  2111     1965.271807  0.020843    0.069033  0.217684   0
autosome   0        2        0        2        0        2        2        0        1        0        0.134223  0.976746  1825.000000  1867     1744.658367  0.925013    0.065528  0.187283   0
autosome   2        0        2        0        1        1        2        0        1        0        0.428433  0.086604  312.000000   318      295.865179   0.088050    0.069606  0.107388   0
autosome   2        0        2        0        2        0        2        0        1        0        0.000004  0.000776  8631.000000  8827     8237.769116  0.020505    0.066753  0.296331   0
autosome   2        0        0        2        2        0        2        0        1        0        0.094372  0.145061  133.000000   136      127.015283   0.147059    0.066064  0.175296   0

```

F(A|B) statistics can be calculated using this file, for example in R:


```
FQ_jksfs=read.csv("FQ.L30MQ25_ontarget.jksfs.xz") %>%
  subset(sex_chrom=="autosome") 

FQ_fab_jk = FQ_jksfs %>% pivot_longer(ends_with('anc'), names_to='pop1', values_to='anc') %>%
  pivot_longer(ends_with('der'), names_to='pop2', values_to='der') %>% 
  dplyr::filter(anc==1, der==1) %>% dplyr::select(pop1, pop2, anc, der, tau, rep, n_endo) %>%
  dplyr::mutate(pop1=substr(pop1, 1, 3), pop2=substr(pop2, 1,3)) %>% 
  dplyr::filter(pop1==pop2) %>% dplyr::group_by(pop1, rep) %>% 
  dplyr::summarize(fab=weighted.mean(tau, n_endo))

FQ_fab = FQ_fab_jk %>%  dplyr::group_by(pop1) %>%
  dplyr::summarize(mean_fab=mean(fab), sdjk = sqrt((n() - 1) / n() * sum((mean_fab - fab)^2))) 

```

#### vcf-file
This file, named {out}.vcf contains a vcf file with i) random read samples, ii) genotype likelihoods and iii) genotype probabilities for all sites with coverage.

#### snp-file
This file, named {out}.snp.xz contains similar info as the VCF file, but more easily readable in R.This file contains information regarding the refrence and alternative allele counts in each position, and the genotype likelihoods.

```
chrom  pos        map         ref  alt  tref  talt  G0          G1          G2          p         random_read  sf
1      1015154    0.000000    C    A    1     0     -0.002962   -2.167954   -5.458569   0.003400  0            0
1      1092071    0.000000    C    A    1     0     -0.003161   -2.139916   -5.197744   0.003629  0            0
1      1795131    0.028000    T    G    1     0     -0.002753   -2.199452   -6.323516   0.003159  0            0
1      2455633    0.518000    C    G    1     0     -1.624553   -0.835890   -0.080742   0.903303  1            1
1      2830189    0.662500    C    G    1     0     -0.027335   -1.258003   -2.237082   0.033397  0            2
1      2847985    0.677100    A    T    1     0     -0.000340   -3.106295   -8.238986   0.000391  0            3

```

#### pi-file

This file, named {out}.pi.xz contains the pairwise differences used for the calculation of the f-statistics.

The column "sex_chrom" indicates if the pi is calculated using autosomes or the sex chromosomes. Coulumns "pop1" and "pop2" list the two populations pi is estimated between, and "is_between" is True if pop1 and pop2 are not the same population (i.e the within population pairwise differences are calculated). The columns "sd" and "sterr" represents standard deviation and standard error, respectively.

```
sex_chrom  pop1              pop2              is_between  pi        sd        sterr
autosome   ALT               ALT               False       0.046972  0.002154  0.046409
autosome   ALT               CHA               True        0.079208  0.001168  0.034179
autosome   ALT               DEN               True        0.308555  0.001155  0.033984
autosome   ALT               PAN               True        0.305752  0.001218  0.034899
```
#### f-files
Currently there are seperate output files for f2, f3 and f4 statistics, names {out}.f2.xz, {out}.f3.xz and {out}.f4.xz.
These files contain the names of the individuals the statistics is calculated for, type of data (autosomal vs. sex chromosome), value of the statistics and the uncertainity.

Admixslug outputs additional files named {out}.f2.jk.xz, {out}.f3.jk.xz and {out}.f4.jk.xz. These files contain the names of the individuals the statistics is calculated for, type of data (autosomal vs. sex chromosome) and the value of the statistic for each JK resample.

Most important output file among these is the f4-file, which lists the f4-statistics calculated for all 4 combinations of the target, states, and the ancestral population provided when running admixslug. The coulumn sterr reports the standard error of the calculated statistics.

```
sex_chrom  A    B    C    D    f4                       sterr
autosome   ALT  CHA  DEN  FQ   0.0073719974581820434    0.001107
autosome   ALT  CHA  DEN  PAN  0.001100020360313171     0.000607
autosome   ALT  CHA  DEN  VIN  0.01046360859292582      0.001053
autosome   ALT  CHA  FQ   DEN  -0.0073719974581820434   0.001107
autosome   ALT  CHA  FQ   PAN  -0.006271977097868874    0.001085
autosome   ALT  CHA  FQ   VIN  0.003091611134743774     0.000862
autosome   ALT  CHA  PAN  DEN  -0.001100020360313171    0.000607
autosome   ALT  CHA  PAN  FQ   0.006271977097868874     0.001085
```

## Citation
Our manuscript is currently under review, but if you use admixslug, you can cite our preprint:
https://www.biorxiv.org/content/10.64898/2026.08.10.743885v1

## Contact
Benjamin Peter [benjamin_peter@eva.mpg.de](benjamin_peter@eva.mpg.de), 
Arev Sümer [arev_suemer@eva.mpg.de](arev_suemer@eva.mpg.de)

## License
This project is covered under the BSD 3-Clause License.


## Documentation
Full description of the algorithm is available in the supplementary information of our manuscript which will be soon on bioarxiv.
Some less up to date files can be found currently in [docs/admixslug.pdf](docs/admixslug.pdf).
Changes are that `admixslug --help` will give more up-to-date information.

Full command and parameters can be found by typing `admixslug --help`:
```
usage: admixslug [-h] [-v] [--target-file TARGET_FILE] [--ref REF_FILES] [--seed SEED]                
                 [--sex-chroms SEX_CHROMS] [--bamfile BAMFILE] [--force-target-file]                  
                 [--deam-cutoff DEAM_CUTOFF] [--minmapq MINMAPQ] [--min-length MIN_LENGTH]            
                 [--length-bin-size LENGTH_BIN_SIZE] [--report-alleles] [--vcfgt VCFGT]               
                 [--target TARGET] [--dont-est-contamination] [--dont-est-error] [--est-bias]         
                 [--dont-est-F] [--est-tau] [--F0 [F0 ...]] [--tau0 [TAU0 ...]] [--e0 E0] [--b0 B0]   
                 [--c0 C0] [--max-iter MAX_ITER] [--ll-tol LL_TOL] [--ptol PTOL] [--dont-split-lib]   
                 [--autosomes-only] [--downsample DOWNSAMPLE]                                         
                 [--fake-contamination FAKE_CONTAMINATION] [--deam-bin-size DEAM_BIN_SIZE]            
                 [--len-bin-size LEN_BIN_SIZE] [--jk-resamples JK_RESAMPLES] [--male] [--female]      
                 [--chroms CHROMS] [--outname OUTNAME] [--no-snp] [--no-cont] [--no-pars]             
                 [--no-sfs] [--output-vcf] [--output-jk-sfs] [--output-fstats]                        
                 [--states [STATES ...]] [--het-states [HET_STATES ...]]                              
                 [--homo-states [HOMO_STATES ...]] [--state-file STATE_FILE]                          
                 [--random-read-samples [RANDOM_READ_SAMPLES ...]] [--cont-id CONT_ID]                
                 [--ancestral ANCESTRAL] [--filter-delta FILTER_DELTA] [--filter-pos FILTER_POS]      
                 [--filter-map FILTER_MAP] [--filter-high-cov FILTER_HIGH_COV] [--filter-ancestral]   

Infer sfs and contamination from low-coverage and contaminated genomes                                

options:                                                                                              
  -h, --help            show this help message and exit                                               
  -v, --version         show program's version number and exit                                        
  --target-file TARGET_FILE, --infile TARGET_FILE, --in TARGET_FILE                                   
                        Sample input file (csv). Contains individual specific data, obtained from a   
                        bam file. - Fields are chrom, pos, map, lib, tref, talt" - chrom:             
                        chromosome - pos : physical position (int) - map : rec position (float) -     
                        lib : read group. Any string, same string assumes same contamination - tref   
                        : number of reference reads observed - talt: number of alt reads observed     
  --ref REF_FILES, --ref-file REF_FILES                                                               
                        refernce input file (csv). - Fields are chrom, pos, ref, alt, map, X_alt,     
                        X_ref - chrom: chromosome - pos : physical position (int) - ref : refrence    
                        allele - alt : alternative allele - map : rec position (float) - X_alt,       
                        X_ref : alt/ref alleles from any number of sources / contaminant              
                        populations. these are used later in --cont-id and --state-id flags           
  --seed SEED           random number generator seed for resampling                                   
  --sex-chroms SEX_CHROMS                                                                             
                        The chromosomes to be used as sex chromosomes. If not set, - chromsomes       
                        starting wth any of [XYZW] are sex chromosomes                                
  --vcfgt VCFGT, --vcf-gt VCFGT, --vcf-target_file VCFGT                                              
                        VCF input file. To generate input format for admixfrog in genotype mode,      
                        use this.                                                                     
  --target TARGET, --name TARGET, --sample-id TARGET                                                  
                        sample name if target is read from vcf or geno file. written in output of     
                        f-stats                                                                       
  --no-sfs              Disable output of sfs                                                         
  --output-vcf          Enable output of vcf                                                          
  --output-jk-sfs       write a SFS file for each JK resample                                         
  --output-fstats       write all F-stats involving target                                            
  --states [STATES ...], --state-ids [STATES ...]                                                     
                        the allowed sources. The target will be made of a mix of all homozygous and   
                        heterozygous combinations of states. More than 4 or 5 sources have not been   
                        tested and are not recommended. Must be present in the ref file               
  --het-states [HET_STATES ...]                                                                       
                        Exact het states to be given. If missing or empty, will use all possible      
                        het states                                                                    
  --homo-states [HOMO_STATES ...]                                                                     
                        Which homozygous states to include. If missing or empty, use all homozygous   
                        states                                                                        
  --state-file STATE_FILE, --pop-file STATE_FILE                                                      
                        Population assignments (yaml format). Doesn't currently support het/homo      
                        states                                                                        
  --random-read-samples [RANDOM_READ_SAMPLES ...], --pseudo-haploid [RANDOM_READ_SAMPLES ...]         
                        Set a sample as a pseudo-haploid random-read sample for the reference. This   
                        means when creating a reference, only one allele is taken.                    
  --cont-id CONT_ID, --cont CONT_ID                                                                   
                        the source of contamination. Must be specified in ref file                    
  --ancestral ANCESTRAL, -a ANCESTRAL                                                                 
                        Outgroup population with the ancestral allele. By default, assume ancestral   
                        allele is unknown                                                             
  --filter-delta FILTER_DELTA                                                                         
                        only use sites with allele frequency difference bigger than DELTA (default    
                        off)                                                                          
  --filter-pos FILTER_POS                                                                             
                        greedily prune sites to be at least POS positions apart                       
  --filter-map FILTER_MAP                                                                             
                        greedily prune sites to be at least MAP recombination distance apart          
  --filter-high-cov FILTER_HIGH_COV, --filter-highcov FILTER_HIGH_COV                                 
                        remove SNP with highest coverage (default 0.001, i.e. 0.1% of SNP are         
                        removed)                                                                      
  --filter-ancestral    remove sites with no ancestral allele information                             

bam parsing:                                                                                              
  --bamfile BAMFILE, --bam BAMFILE                                                                        
                        Bam File to process. Choose this or target_file. The resulting input file         
                        will be writen in {out}.in.xz, so it doesn't need to be regenerated. If the       
                        input file exists, an error is generated unless --force-target-file is set        
  --force-target-file, --force-bam, --force-infile                                                        
  --deam-cutoff DEAM_CUTOFF                                                                               
                        reads with deamination in positions < deam-cutoff are considered separately       
  --minmapq MINMAPQ     reads with mapq < MINMAPQ are removed                                             
  --min-length MIN_LENGTH                                                                                 
                        reads with length < MIN_LENGTH are removed                                        
  --length-bin-size LENGTH_BIN_SIZE                                                                       
                        if set, reads are binned by length for contamination estimation                   
  --report-alleles      whether contamination/error rates should be conditioned on alleles present        
                        at locus                                                                          

options that control estimation of model                                                                  
                                  parameters:                                                             
  --dont-est-contamination                                                                                
                        Don't estimate contamination (default do)                                         
  --dont-est-error      estimate sequencing error per rg                                                  
  --est-bias            estimate reference bias independent from error                                    
  --dont-est-F          Estimate F (distance from ref, default False)                                     
  --est-tau, -tau       Estimate tau (population structure in references)                                 
  --F0 [F0 ...]         initial F (should be in [0;1]) (default 0)                                        
  --tau0 [TAU0 ...]     initial log-tau (default 0), at most 1 per source                                 
  --e0 E0, -e E0        initial error rate                                                                
  --b0 B0, -b B0        initial ref bias rate                                                             
  --c0 C0, -c C0        initial contamination rate                                                        

options that control the algorithm behavior:                                                              
  --max-iter MAX_ITER, -m MAX_ITER                                                                        
                        maximum number of iterations                                                      
  --ll-tol LL_TOL       stop EM when DeltaLL < ll-tol                                                     
  --ptol PTOL           stop EM when parameters change by less than ptol                                  
  --dont-split-lib      estimate one global contamination parameter (default: one per read group)         
  --autosomes-only      Only run autosomes                                                                
  --downsample DOWNSAMPLE                                                                                 
                        downsample coverage to a proportion of reads                                      
  --fake-contamination FAKE_CONTAMINATION                                                                 
                        Adds fake-contamination from the contamination panel                              
  --deam-bin-size DEAM_BIN_SIZE, --deam-bin DEAM_BIN_SIZE                                                 
                        bin size for deamination                                                          
  --len-bin-size LEN_BIN_SIZE, --len-bin LEN_BIN_SIZE                                                     
                        bin size for read length                                                          
  --jk-resamples JK_RESAMPLES, --n-resamples JK_RESAMPLES                                                 
                        number of resamples for Jackknife standard error estimation                       
  --male                Assumes haploid X chromosome. Default is guess from coverage. currently           
                        broken                                                                            
  --female              Assumes diploid X chromosome. Default is guess from coverage                      
  --chroms CHROMS, --chromosome-files CHROMS                                                              
                        The chromosomes to be used in vcf-mode.                                           

output name and files to be generated:                                                                    
  By default, all files are generated. However, if any of the --no-* options are used to disable          
  specific files                                                                                          

  --outname OUTNAME, --out OUTNAME, -o OUTNAME                                                            
                        Output file path (without extensions)                                             
  --no-snp              Disable writing posterior genotype likelihood to file with extension              
                        .snp.xz                                                                           
  --no-cont             Disable writing contamination estimates to file with extension .bin.xz            
  --no-pars             Disable writing parameters to file with extension .pars.yaml                      
```
