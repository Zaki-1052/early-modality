duet software installation and running guide
For analysis of duet constructs, sequenced on short-read platforms and prepared using the following biomodal multiomics solutions:

biomodal duet 6-base mosaic

biomodal duet +modC mosaic

biomodal duet evoC

biomodal duet +modC

This documentation is compatible with duet pipeline v1.5.0 or later and biomodal CLI v2.0.0 or later.

Important

Please note that mosaic modes require duet pipeline v1.6.0 or later and biomodal CLI v2.1.0 or later.

Warning

For Research Use Only. Not for use in diagnostic procedures.

Getting started with the biomodal duet pipeline
Overview
The biomodal duet multiomics pipeline is a bioinformatics workflow designed to analyse FASTQ files produced by next generation sequencing of the duet construct generated using biomodal duet. Before running the pipeline, you need to install the biomodal Command Line Interface (CLI) on a cloud platform or High-Performance Computing (HPC) cluster.

About this guide
This guide walks you through:

Downloading the required files

Installing the CLI

Preparing your compute environment

Using the CLI

Importing the pipeline

Updating the pipeline

Important

The biomodal duet multiomics pipeline runs in a Linux environment and we recommend the use of a recent version of Linux.

It is recommended that setup and installation be performed by your system administrator (i.e., the person responsible for managing your organisation’s IT systems).

Sections which need to be completed by a system administrator will be shown by the following:

Caution

This section contains information intended for system administrators

Once the setup is complete, you’ll be able to run your analyses with minimal technical involvement. If you need support with any of the steps or installation, please contact us at support@biomodal.com. If your inquiry is related to the CLI or duet pipeline software, please include the output zip file of the biomodal get diagnostics command in your inquiry.

What’s included in the biomodal duet pipeline
Pipeline components

Standard and bespoke trimming of duet 6-base mosaic, +modC mosaic, evoC and +modC FASTQ files

FASTQ resolution to convert raw paired-end duet 6-base mosaic, +modC mosaic, evoC and +modC reads into resolved, error-suppressed 4-base genomic reads with accompanying epigenomic information

Reference genome and control alignment using BWA_MEM

Lane-merging of aligned BAM files

Forking of aligned genome reads and control reads into separate BAM files and analysis pathways

Deduplication of the genome and long control BAM files

Pipeline outputs

Modified cytosine quantification in CpG context

Optional modified cytosine quantification in CHG and CHH contexts

Germline variant calling with optional joint variant calling, somatic variant calling, and allele-specific methylation calling

Genetic accuracy analysis using controls

Analysis and generation of quality metrics associated with the genome-aligned reads and the control-aligned reads

Generation of summary reports in Excel and HTML formats

About the pipeline and Command Line Interface (CLI)
Important

The biomodal CLI and duet pipeline is not supported on Windows platforms. We recommend you use a recent version of Linux.

The biomodal pipeline and CLI utilises Nextflow as the orchestration tool that will leverage the capabilities of your compute platform to process your data through the duet pipeline.

Nextflow will act as an orchestrator performing the following tasks:

Launching Virtual Machines or HPC nodes

Copying input files to the virtual machines or HPC nodes

Downloading and running container images with appropriate software dependencies

Executing analyses on the virtual machines or HPC nodes

Transferring outputs from analyses to local or cloud storage

Organise output files into a convenient directory structure

Coordinating the channelling of outputs from one stage of analysis to the next

The following instructions are intended to be executed at the command line with Bash on a Linux platform, or via a Cloud Shell in a browser.

Bash is a format of command structure command [OPTIONS] arguments.

If you prefer to use the graphical user interface (GUI) of your Cloud provider console through the browser, searching the command line instructions will lead you to the platform specific documentation with the steps that need to be taken in the relevant cloud console.

Sharing event & metric data with biomodal
To help ensure the best possible user experience and fast technical support, we highly recommend enabling event and metrics sharing. This opt-in feature allows biomodal to better understand how the CLI is being used in real-world environments and to proactively offer support, improvements, and bug fixes.

By sharing usage and performance metrics, you’re helping our support and development teams:

Identify and troubleshoot issues more quickly

Deliver targeted improvements and updates

Monitor pipeline health and performance across environments

Benchmark and tune future versions of the software

If you opt in, the CLI will send non-sensitive metadata back to biomodal. This includes:

Installation and usage events e.g. when the CLI is downloaded, installed, or run

Pipeline run status and configuration, such as success/failure, pipeline version, resource usage, and execution times

What we do NOT collect:

FASTQ, BAM, VCF, or any input/output files

Personally identifiable information related to the pipeline sample data

We do not share any data with third parties and all event information is registered against your user account within biomodal’s internal systems, accessible by our internal support team. For more information, please see Event codes shared with biomodal.

Enabling event and metric sharing helps us to help you; the more we understand about how the pipeline is used in different environments, the faster we can respond to issues and improve future releases. Please let your system administrator know whether to enable event sharing as part of the installation.

How to opt in

During the CLI installation process (biomodal init), you will be asked:

Telemetry:

If you enable optional telemetry sharing, you are helping biomodal improve
the CLI through non-sensitive usage metrics and faster support, while keeping
your data files and personal information private.

Would you like to share anonymous usage events with biomodal? This includes
actions like downloading and running the CLI. [y/N]:

Would you like to share anonymous metrics with biomodal? This includes metadata
about the results at the end of your run. [y/N]:
Type y to opt in for event and telemetry sharing. The CLI will automatically handle event registration for future runs.

How to opt out

You can decline event and metrics sharing via any of these methods:

During biomodal init, select n when prompted

Manually, by editing your cli_config.yaml file and updating the following lines:

telemetry:
  share_events: false
  share_metrics: false
Manually, by running the following commands:

biomodal set cli_config telemetry.share_events=false
biomodal set cli_config telemetry.share_metrics=false
Then you can check your updated settings with:

biomodal get cli_config telemetry
telemetry:
  share_events: false
  share_metrics: false
Support
Feel free to contact us at support@biomodal.com. If your inquiry is related to the CLI or duet pipeline software, please include the output zip file of the biomodal get diagnostics command in your inquiry.

Downloading the installation script
Before installing the CLI, you need to download the biomodal CLI binary.

This section helps you:

Choose the correct approach for your system (HPC or Cloud)

Confirm minimal software requirements

Download the CLI

Important

The following section involves cloud infrastructure setup or requires HPC admin privileges so must be performed by a system administrator.

Once the setup is complete, the analyses can be run with minimal technical involvement.

Choose your environment
Caution

This section contains information intended for system administrators

The biomodal duet pipeline supports these environments:

HPC clusters (running on Linux OS only)

Cloud platforms (AWS and GCP)

Check software requirements & permissions
Caution

This section contains information intended for system administrators

The software required on your system depends on the platform you intend to use.


AWS
Please ensure that the following tools are installed:

Bash (4+)
To check your version, run:

bash --version
Java (17+, up to 24)
To see which version of Java you have, run:

java -version
If you don’t have Java installed, please see the Java installation guide. Most OpenJDK versions are also compatible as long as you choose a distribution that is supported by Seqera Nextflow.

Docker (20.10+)
A running Docker daemon is only required during the initial setup (i.e., when running biomodal init) to transfer the Docker images into your cloud’s Docker images registry. It is not required when running analyses. To check your version, run:

docker --version
If you don’t have Docker installed, please see the Docker installation guide.

Please see the cloud platform documentation for further detailed instructions:

AWS documentation for Amazon Web Services setup


GCP

HPC (LSF, PBS, SGE, SLURM)

Other cloud platforms (Azure)
Authentication & configuration
Caution

This section contains information intended for system administrators

Upon login, a local ~/.biomodal/.biomodal-auth.json file will be created to control the tokens required to authorise access to the biomodal resources

The default location of this file is in the current CLI instance directory

Each user needs their own token file for running the CLI if event and metrics sharing is enabled (for more information, please see Sharing event & metric data with biomodal)

About software updates and sharing usage data
Caution

This section contains information intended for system administrators

The CLI can send runtime event logs to biomodal to help support teams troubleshoot. For more information, please see Sharing event & metric data with biomodal.

Installing the biomodal CLI
Important

The following section involves cloud infrastructure setup or requires HPC admin privileges so must be performed by a system administrator. Once the setup is complete, the analyses can be run with minimal technical involvement.

Preventing timeout
Because some analyses can run for several hours or even days, we recommend running installation and pipeline commands inside a terminal multiplexer like tmux or screen. This ensures your job won’t be interrupted if your connection drops or you close your terminal window.

Installation on Cloud VMs

AWS (Amazon Web Services)
Please see the Installation on AWS Cloud VMs for detailed instructions on setting up the biomodal CLI in an AWS environment.


GCP (Google Cloud Platform)
Installing on HPC clusters or larger single-node VMs
Caution

This section contains information intended for system administrators

We recommended a centralised module deployment for all HPC platforms. Please reach out to your HPC administrator for assistance.

However if the user lacks the necessary permissions to install software centrally, or when local user software installations need to be separate to not interfere with other installations, please download and run the CLI locally - but this option is not preferred.

biomodal CLI installation
Caution

This section contains information intended for system administrators

We have enabled a simple tool to directly download all the required software to your local computer, HPC node, or cloud VM.

Please run the following command from a Linux terminal or cloud shell:

bash <(curl https://app.biomodal.com/cli/installer)
This script will download the latest version of the CLI and ask you for any necessary configuration options on your system.

You will be asked for the location where you like to install the CLI, like this example:

🧬 biomodal CLI Installer
-------------------------

📦 Default installation directory: /home/my-user/.local/bin
Would you like to use a different directory? [y/N]

✅ Using default installation directory: /home/my-user/.local/bin

⬇️ Downloading the biomodal CLI for linux ...

📦 Extracting archive...

✅ Added /home/my-user/.local/bin to your PATH in /home/my-user/.bashrc
🔁 Please restart your shell or run: source /home/my-user/.bashrc

🎉 biomodal CLI has been installed to: /home/my-user/.local/bin/biomodal
🚀 Run 'biomodal --help' to explore available commands, or 'biomodal init' to configure the biomodal tools!
After installation, you can run the CLI using the biomodal command.

Note

Please note that this only installs the biomodal CLI itself. Pipelines need to be installed as per the instructions provided later in this guide.

To update the CLI in the future, simply re-run the installation script, choosing the same installation directory. (To retrieve the installation directory, you can run dirname "$(which biomodal)".)

Important

For instructions on how to set up an HPC module, please see the HPC Module Installation document.

HPC set up recommendations
Caution

This section contains information intended for system administrators

Overview
When running the duet pipeline on HPC clusters, it’s important to configure your environment correctly to avoid job failures and ensure optimal performance. This section outlines recommended settings for managing temporary directories, scratch space, memory and CPU limits, and scheduler-specific configurations.

These shell environment settings/variables should be added to your cluster environment configuration files. These include .bashrc, .bash_profile, .profile or equivalent config file in order to ensure they are set correctly when the jobs are submitted on your cluster.

Note

Defining these variables within your startup scripts will define these variables for the respective user, and so could impact other pipelines using Apptainer/Singularity. Please consult with your cluster administrator before making these changes.

If not using the duet software for an extended period of time, it is recommended to remove or comment out these lines until resuming analysis with the duet software pipeline.

Important

Please add any bespoke modifications at the end of the nextflow_override.config file to avoid conflicts with the default settings. Nextflow will cascade all settings so any additional process {}, executor {}, apptainer {} or singularity {} settings added at the end of the file will override the default settings for all processes, and any additional withName: settings will override the default settings for the specified module(s).

Important

Always validate changes by running biomodal run duet --test before processing full datasets.

Confirm with your system administrator if you’re unsure about your scheduler’s default behaviour.

Allocating sufficient space for temporary files
The pipeline (especially when using Singularity or Apptainer containers) creates large temporary files in /tmp. If your cluster has limited space in this directory, jobs may fail due to insufficient disk space. We recommend the following:

Bind a larger, custom temporary directory in your nextflow_override.config:

apptainer {
  enabled = true
  autoMounts = true
  runOptions = "--bind /scratch/tmp:/tmp"
}
This tells Apptainer: “Use /scratch/tmp for your temp files instead of the default /tmp. You can alternatively set this for Singularity by replacing apptainer with singularity.

Alternatively, use environment variables for flexibility:

apptainer {
  enabled = true
  autoMounts = true
  envWhitelist = "TMPDIR,APPTAINER_TMPDIR,APPTAINER_CACHEDIR,NXF_APPTAINER_CACHEDIR"
  runOptions = '--bind "$TMPDIR:/tmp"'
  // Alternatively map $TMPDIR inside the container to enable use of the environment variable directly
  runOptions = '--bind "$TMPDIR:$TMPDIR"'
}
Set the following in your shell environment:

export TMPDIR=/your/larger/tmp
export APPTAINER_TMPDIR=$TMPDIR
(Optional) to manage where containers are downloaded and stored, define:

export APPTAINER_CACHEDIR=/your/cache/dir
export NXF_APPTAINER_CACHEDIR=$APPTAINER_CACHEDIR
Ensure that this cache directory matches the libraryDir setting in nextflow_override.config.

Additionally, try adding wider cluster options to the process section in nextflow_override.config if you are still experiencing issues related to temporary files:

process {
  executor = "slurm"
  containerOptions = "--bind /<your local tmp path>:/tmp"
}
Important

We strongly recommend that both TMPDIR and APPTAINER_TMPDIR environment variables are set on the head/controller node before any jobs are submitted. This should ensure that the temporary files are written to the correct location.

If you don’t do this, and your /tmp directory fills up, you may see an error like this:

Error in tempfile() using template /tmp/parXXXXX.par:
Parent directory does not exist

Error in tempfile() using template /<your local tmp path>/parXXXXX.par:
Parent directory (/<your local tmp path>/) does not exist at /venv/bin/parallel
Please note that the variable names may change slightly depending on whether you are using Singularity or Apptainer:

Container Environment Variables
Singularity variable

Apptainer variable

SINGULARITY_CACHEDIR

APPTAINER_CACHEDIR

SINGULARITY_TMPDIR

APPTAINER_TMPDIR

SINGULARITYENV_NXF_TASK_WORKDIR

APPTAINERENV_NXF_TASK_WORKDIR

NXF_SINGULARITY_CACHEDIR

NXF_APPTAINER_CACHEDIR

Ensure your Apptainer installation includes a Singularity symlink in your $PATH and add these variables to your local .bashrc, .bash_profile, .profile or equivalent config file if using Apptainer with a Singularity profile in nextflow_override.config.

Per-task or CPU memory reservation for LSF
Default LSF cluster settings works with a per-core memory limits mode, so it divides the requested memory by the number of requested cpus. If your LSF cluster is configured differently, it is recommended that you try to add the following settings to the LSF executor section in the nextflow_override.config file in the biomodal script folder.

executor {
  name = "lsf"
  perTaskReserve = false
  perJobMemLimit = true
}
LSF Executor scratch space
You can dynamically use LSF scratch space per job using the following settings in the nextflow_override.config file in the biomodal script folder.

process {
  executor = "lsf"
  scratch = "$SCRATCHDIR/$LSB_JOBID"
}
This ensures temporary files are written to isolated, job-specific directories and cleaned up after job completion.

Wall-time and minimum CPU settings
In some clusters, it is recommended to set a “wall-time”, i.e. the max time a job can run before it is terminated. There may also be a “minimum CPU” and/or queue requirement to start jobs in your cluster. You can set these in your nextflow_override.config:

process {
  executor = "slurm"
  memory = “16GB”
  cpus = 4
  nodes = 2
  time = "24h"
  params.cpuNum = 1
  queue = "default"
}
Adjust executor, time, queue, and cpuNum to match your local scheduler and policies.

Setting wall-time and SLURM account via environment variables
You can use environment variables to configure SLURM options dynamically without editing the config file. This is useful when sharing a config across users or environments with different account names or time limits.

Export the variables in your shell before running the pipeline:

export SLURM_ACCOUNT=your-account-name
export NF_TIME=6h
Then reference them in nextflow_override.config:

process {
  executor       = "slurm"
  queue          = "normal"
  def nfTime     = System.getenv('NF_TIME')
  time           = nfTime ?: null
  def slurmAcct  = System.getenv('SLURM_ACCOUNT')
  clusterOptions = slurmAcct ? "--account=${slurmAcct}" : ""
}
Note

time and passing --time via clusterOptions both set the SLURM wall-time — use one or the other, not both. System.getenv() is evaluated by Nextflow on the head node at startup, so the variables must be exported before launching the pipeline.

Set queue, CPU, RAM and DISK per module
The duet pipeline supports fine-grained resource customisation per module using withName: in the process section. This allows you to allocate additional resources for memory- or CPU-intensive steps. For example, you can set the CPU, RAM, or DISK requirements for the BWA_MEM2 and PRELUDE modules as follows:

process {
  // Default settings for all modules not overridden below
  cpus = 16
  memory = "16GB"
  queue = "default"
  time = "24h"
  disk = "800GB"

  // Specifically overriding settings for a module
  withName: 'BWA_MEM2' {
    memory = "64GB"
    queue = "high-mem"
    time = "48h"
  }

  withName: 'PRELUDE' {
    cpus = 32
    memory = "32GB"
    queue = "large-cpu"
  }
}
Use this to align specific pipeline steps with available HPC queues and avoid resource contention or throttling.

Warning

AWS Batch caveat for the disk directive. On AWS Batch the disk directive is not honoured, Nextflow only forwards cpus and memory to Batch, and worker disk is set by the EBS root volume of the compute environment’s launch template. Setting disk in nextflow_override.config has no effect on the storage a Batch task receives on AWS. To change worker disk, resize the launch template EBS volume for the compute environment the queue points to. See the AWS installation guide’s Worker Storage and Disk Sizing section for details.

Memory settings for SGE/OGE/UGE clusters
If you’re on a cluster that doesn’t support memory flags like h_rt, h_rss, or mem_free, you can pass memory requirements via clusterOptions.

Option 1: Apply globally

process {
  cpus = 16
  memory = "16GB"
  queue = "short"
  time = "24h"
  disk = "800GB"
  clusterOptions = { "-l h_vmem=${task.memory.toString().replaceAll(/[\sB]/,'')}" }
}
Option 2: Apply per module

withName: 'BWA_MEM2' {
  cpus = 32
  clusterOptions = "-l h_vmem=64GB"
  memory = null
  queue = "long"
  time = "48h"
}
If your cluster uses per-core rather than per-job memory limits, divide the total memory by the number of CPUs when setting h_vmem.

Alternative locations for Nextflow assets
By default, a .nextflow/ directory is created in your instance directory to store logs and cached plugins. Some HPC systems, especially if you are using HPC modules, may have restrictions on users writing to shared directories. In this case, you can change the default location by setting the NXF_HOME and NXF_CACHE_DIR environment variable to point to an alternative location with sufficient write permissions. You may also consider using a non-default location for Nextflow’s log file by setting the NXF_LOG_FILE environment variable. Example: NXF_LOG_FILE="$HOME/.nextflow.log"

Using the CLI
This section walks you through how to use the biomodal CLI, from running commands and importing the pipeline. It also includes input file requirements, troubleshooting tips, and details on expected outputs.

Important

Please read through this entire section before starting your analysis and save for future reference.

Assay modes
Important

Use the mode (--mode parameter) that corresponds to the assay used to prepare your FASTQ files:

Assay mode mapping
Assay

duet 6-base mosaic

duet +modC mosaic

duet evoC

duet +modC

Mode

mosaic_6bp

mosaic_5bp

6bp

5bp

Command structure and usage
biomodal
This will display:

Command line tools to configure, download, launch, and update biomodal analysis software.

Usage:
  biomodal [command]

Available Commands:
  auth        Login to biomodal
  download    Download pipeline, data, or images from biomodal servers
  get         Retrieve information about your configuration
  init        Initialize the biomodal environment
  list        List available pipelines and reference files, along with their versions
  report      Send a duet metrics report to biomodal
  run         Run a pipeline or analysis
  set         Configure the biomodal CLI

Optional Flags:
  --help, -h                           help for biomodal
  --instance-directory, -d [string]    Path to the instance directory.
                                       This is where biomodal stores your configuration files, pipeline, and test data.
                                       You only need to set this once during 'biomodal init'.
                                       Default: /biomodal
  --verbose, -v                        Increase logs verbosity

Use "biomodal [command] --help" for more information about a command.
Each command has parameters and options.

Instance Directory
The instance directory is where biomodal stores all configuration files, test data, and pipeline files for a specific analysis instance, allowing you to manage multiple analyses in parallel on the same system without conflicts.

The instance directory is created and populated automatically when you run biomodal init.

To check your current instance directory, run this from the directory where the biomodal CLI config files are installed:

biomodal get cli_config instance_directory
Most CLI commands require you to specify the instance directory, as it tells the CLI where to find your settings, as well as pipeline and test data. The easiest way to ensure all commands use the correct directory is to set the BIOMODAL_INSTANCE_DIRECTORY environment variable:

export BIOMODAL_INSTANCE_DIRECTORY=/path/to/your/instance/dir
If you do not set this variable, you will need to provide the instance directory path explicitly with every command, using the -d / --instance-directory flag.

We recommend you set this environment variable in your local .bashrc, .bash_profile, .profile or equivalent configuration file.

You can control how you specify this variable in this decreasing order of preference:

path specified with the -d / --instance-directory flag when running the command (must be specified every time you run a biomodal command).

path specified by the BIOMODAL_INSTANCE_DIRECTORY environment variable.

current working directory when you run a biomodal command.

You can have multiple instance directories, each corresponding to a different dataset or configuration, enabling multiple workflow configurations.

A typical instance directory structure looks like this:

/path/to/your/instance/dir/
├── .biomodal                  # Contains biomodal's main log files and authentication token
│   ├── .biomodal.log          # biomodal command line log file
│   └── .biomodal.log.1        # Rotated biomodal log file (1..9)
├── cli_config.yaml            # CLI configuration file
├── nextflow_override.config   # Custom Nextflow configuration
├── .nextflow                  # Contains Nextflow's main log files and plugin cache
│   ├── .nextflow.log          # Nextflow last log file
│   └── .nextflow.log.1        # Rotated Nextflow log file (1..9)
├── pipelines
│   ├── [pipeline_A]
│   │   ├── [version_1]
│   │   │   └── ...             # Pipeline files (Nextflow scripts, Dockerfiles, etc.)
│   │   └── [version_2]
│   │       └── ...
│   └── [pipeline_B]
│       └── [version_1]
│           └── ...
└── test_data                   # Not all pipelines may have test data
    └── [pipeline_A]
        ├── [version_1]
        │   └── ...             # Test data (CEGX_Run_meta.csv and FASTQs)
        └── [version_2]
            └── ...
Input file requirements
The following sections explain how to prepare your input data and directory structure.

Inputs

An optional metadata file in .csv format can be used to describe the samples in the experiment. With duet 1.7.0 and later, it can also specify the FASTQ files to process.

A folder containing the FASTQ files to be run in the pipeline. How these files are identified depends on whether their filenames are specified in the metadata file. If they are not specified in the metadata file, the FASTQ files require a specific format for:

File names

Sequence identifier

Inferred instrument type

These inputs are used to create a Read Group used during alignment. For more information, please see FASTQ filename format.

File structure
The --input-path folder provided for the duet pipeline must contain the .fastq.gz files you would like to analyse.

With duet 1.7.0 and later, you can choose either of the following methods to identify the input FASTQ files:

Add the case-sensitive fields R1, R2, and lane to the metadata file. The R1 and R2 fields specify the corresponding FASTQ filenames, and lane specifies their sequencing lane. When these fields and sample_id contain a value for every row, the pipeline uses the metadata file to select the input files and obtain their sample IDs and lanes. The FASTQ filenames do not need to follow the naming convention described below.

Omit one or more of the R1, R2, and lane fields from the metadata file. The pipeline then discovers FASTQ files in --input-path using the standard filename pattern and obtains the sample ID and lane from each filename.

See Metadata file for the metadata-file format and examples.

FASTQ filename format
The requirements in this section apply when the metadata file does not specify the input filenames. In this mode, FASTQ filenames must conform to the following pattern, which is a standard format output from Illumina BaseSpace demultiplexing:

{sample-id}_{sample-number}_{lane}_{R1|R2}_*.fastq.gz
Rules:

No underscores in sample-id

Must include the sample-number field (even though it is not used by the pipeline) because the filename gets tokenized based on underscores

Must include the lane field (e.g. L001). Files with the same sample ID and different lanes will get merged during processing

FASTQ File Naming Examples
Example: two samples, each pooled across two lanes

CEG900-123-678_S1_L001_R1_001.fastq.gz

CEG900-123-678_S1_L001_R2_001.fastq.gz

CEG900-123-678_S1_L002_R1_001.fastq.gz

CEG900-123-678_S1_L002_R2_001.fastq.gz

CEG900-123-679_S2_L001_R1_001.fastq.gz

CEG900-123-679_S2_L001_R2_001.fastq.gz

CEG900-123-679_S2_L002_R1_001.fastq.gz

CEG900-123-679_S2_L002_R2_001.fastq.gz

Note that you must not have any input files that have the same sample ID and the same lane, such as:

CEG900-123-678_S1_L001_R1_001.fastq.gz
CEG900-123-678_S1_L001_R2_001.fastq.gz
CEG900-123-678_S2_L001_R1_002.fastq.gz
CEG900-123-678_S2_L001_R2_002.fastq.gz
This is NOT allowed as the same sample ID and lane are repeated and will result in input filename collisions while processing.

Merging data from multiple runs
If you have multiple FASTQ files for the same sample from different sequencing runs, then you will likely encounter input filename collisions due to the same sample ID and lane being present in multiple files. To avoid this, you should rename the lane field in the filenames to ensure uniqueness across runs. For example, if you have two runs each with two lanes for sample CEG900-123-678, you could rename the lanes as follows:

Run 1:

CEG900-123-678_S1_L001_R1_001.fastq.gz
CEG900-123-678_S1_L001_R2_001.fastq.gz
CEG900-123-678_S1_L002_R1_001.fastq.gz
CEG900-123-678_S1_L002_R2_001.fastq.gz
Run 2:

CEG900-123-678_S1_L003_R1_001.fastq.gz
CEG900-123-678_S1_L003_R2_001.fastq.gz
CEG900-123-678_S1_L004_R1_001.fastq.gz
CEG900-123-678_S1_L004_R2_001.fastq.gz
FASTQ sequence identifier requirements
The format of the Illumina sequence identifiers in FASTQ files can differ depending upon the software that was used to generate them. The pipeline requires the read identifiers in FASTQ files to comply with the format of the following example:

@A00536:706:HJNLHDRX3:1:2101:2718:1031 1:N:0:ACGGAACA+ACGAGAAC
The table below describes each of the identifiers and their purpose:

FASTQ Sequence Identifier Components
Example data

Description

A00536

Instrument name

706

Run ID

HJNLHDRX3

Flowcell ID

1

Flowcell lane

2101

Tile number

2718

x-coordinate

1031

y-coordinate

1

Member of a pair

N

Filtered

ACGGAACA+ACGAGAAC

Index sequences

Inferred instrument type
The pipeline will infer the instrument type from the instrument name extracted from the first read in each FASTQ file based on the following convention:

Instrument Type Inference
Read ID begins with

Instrument inferred as

@A[0-9]

NovaSeq6000

@L

NovaSeqX

@VL

NextSeq1000

@VH

NextSeq2000

@AV

Element Aviti

Note

If you are using an Element Aviti sequencer, it is also necessary to set a Phred score binning strategy. To activate this, set --additional-params prelude.phred_binning_strategy=element_aviti_4_bins when running the pipeline.

Note

If the sequencer instrument ID in your reads does not conform to the above expectations, for instance if you have renamed your instrument or changed its ID, then the pipeline will not be able to correctly infer your instrument type and will not be able to determine which q-table to use. In this instance, you can supply an override to map your instrument ID to a pattern that matches the expectations. For instance, if your NovaSeq6000 has the instrument ID my_novaseq_id you could map this to an expected ID format for a NovaSeq6000 using --additional-params prelude.instrument_override="my_novaseq_id=A1" . This would instruct the pipeline to treat the instrument ID my_novaseq_id the way it would treat an instrument ID A1 . Since A followed by a number is inferred to be a NovaSeq6000, this would result in the selection of a NovaSeq6000 q-table.

Note

If there is no suitable q-table available, you can direct the pipeline to use the ‘minimum’ Phred score approach, where the Phred score for a resolved base is set to the minimum of the Phred scores on the original and copy strand bases. To activate this approach, set --additional-params prelude.phred=min when running the pipeline.

Use of the extracted flowcell ID and flowcell lane
The sample ID extracted from the FASTQ filename, and the flowcell ID and flowcell lane extracted from the read ID of the first read in the FASTQ file will be used to construct a Read Group which will get passed into the aligner during the alignment step.

The following example shows the Read Group (@RG) generated for sample ID CEG900-123-678, flowcell ID HJNLHDRX3 and flowcell lane 1:

@RG ID:HJNLHDRX3.1 PL:ILLUMINA PU:HJNLHDRX3.1.CEG900-123-678
LB:CEG900-123-678 SM:CEG900-123-678
Metadata file
The pipeline can use an optional metadata file in .csv format. The required layout depends on the duet version:

For duet 1.7.0 and later, use a transposed format with one header row containing the field names, followed by one row per sample. A sample_id column is required, but it does not need to be the first column. This format is also used by modality XPLR and, based on customer feedback, is considered a more conventional metadata-file layout.

For duet versions earlier than 1.7.0, use the existing format with one column per sample. The remaining cells in row 1 contain sample IDs, and the remaining cells in column A contain metadata field names.

In addition to sample_id, the file can contain any number of other metadata fields. These fields are passed through to the Excel and CSV summary reports generated at the end of the pipeline.

The pipeline assumes that this file will be encoded in ASCII and that fields and field names will not contain any commas.

Must be named in the --meta-file argument

Could be placed in the same folder as the FASTQ files, but a full path must be provided in the --meta-file argument

The filename can be anything, but the --meta-file argument must match exactly to the path to the metadata file.

Specifying input filenames in duet 1.7.0 and later
For duet 1.7.0 and later, the metadata file can act as an input-file list. To use this mode, add all of the following case-sensitive fields:

sample_id
The sample identifier to use in pipeline outputs.

lane
The sequencing lane associated with the input files, for example L001. Files for the same sample from different lanes are merged during processing.

R1
The filename of the R1 FASTQ file for the sample and lane.

R2
The filename of the R2 FASTQ file for the sample and lane.

All four fields must be present and contain a value in every row. The R1 and R2 values are matched to files under --input-path. When these requirements are met, the pipeline processes the listed files and obtains the sample IDs and lanes from the metadata file. The filenames therefore do not need to follow the standard duet FASTQ filename convention.

If a sample has FASTQ files from more than one lane, add one row for each sample and lane combination. The same sample_id can be repeated, but each row must have a distinct lane value.

For example:

sample_id,lane,R1,R2,sample-condition,project-id
CEG900-123-678,L001,case-678.read-one.fastq.gz,case-678.read-two.fastq.gz,case,X001
CEG900-123-678,L002,case-678-lane2.read-one.fastq.gz,case-678-lane2.read-two.fastq.gz,case,X001
CEG900-123-679,L001,control-679.read-one.fastq.gz,control-679.read-two.fastq.gz,control,X001
Using the standard FASTQ filename convention
You do not have to specify FASTQ filenames in the metadata file. If one or more of R1, R2, or lane is absent, or if any of these fields is empty for any row, the pipeline reverts to discovering input files under --input-path using the standard FASTQ filename convention. It then obtains the sample ID and lane from each filename as described in FASTQ filename format.

In this mode, the metadata file supplies descriptive information only and does not control which samples are processed. All FASTQ files under --input-path that match the configured input pattern are processed.

For example:

sample_id,sample-condition,sample-sex,lab-technician,project-id
CEG900-123-678,case,male,JM,X001
CEG900-123-679,control,male,JM,X001
CEG900-123-680,case,female,ST,X002
CEG900-123-681,control,female,ST,X002
Example for duet versions earlier than 1.7.0 (one column per sample):

sample_id,CEG900-123-678,CEG900-123-679,CEG900-123-680,CEG900-123-681
sample-condition,case,control,case,control
sample-sex,male,male,female,female
lab-technician,JM,JM,ST,ST
project-id,X001,X001,X002,X002
Starting the pipeline from BAM files
If you have already processed data through the duet pipeline and have generated BAM files, which you have subsequently modified (such as by downsampling), and want to re-run through the duet pipeline to regenerate results, you can use the BAM files as an input to the duet pipeline. The BAM files and their associated index files should be placed in your input directory and should conform to the following filename conventions associated with BAM files generated by the duet pipeline:

The filename prefix should be {sample-id}.genome or {sample-id}.targeted to indicate whether the BAM file is a genome-wide or targeted analysis BAM file respectively.

The filename suffixes should be .bam and .bam.bai for the BAM and index files respectively

{sample-id}.genome*.bam
{sample-id}.genome*.bam.bai

{sample-id}.targeted*.bam
{sample-id}.targeted*.bam.bai
For example, CEG900-123-678.genome.GRCh38Decoy.dedup.bam and CEG900-123-678.genome.GRCh38Decoy.dedup.bam.bai would be valid filenames for a genome-wide analysis BAM file and its associated index file. Note that sample IDs will be determined as the prefix of the BAM file before the first period, so in this example the sample ID would be CEG900-123-678.

If there are both FASTQ files and BAM files in the input directory, the duet pipeline will process the FASTQ files from the beginning of the pipeline, and will introduce the BAM files into the pipeline at the appropriate step.

If you only have BAM files and no FASTQ files in the input directory, you will need to add the parameter --additional-params alert_missing_inputs=false to the command line when running the duet pipeline to circumvent a validation check that expects to find FASTQ files in the input directory.

If you want the pipeline to look in a different location for the BAM files than the FASTQ files, you can use the --additional-params input_bam_path=<path> option to specify a different location for the BAM files.

Before you start
Avoid session timeouts in long analysis runs
To avoid session timeouts during long analysis runs, use a terminal multiplexer. For more information, please see Preventing timeout.

Check processing and storage requirements
For more information on the minimum requirements for each module in the pipeline, please see Module requirements.

Please check the minimum resource requirements to ensure you allocate sufficient CPU, RAM, and disk space depending on your chosen analysis profile. Your cloud tenancy or HPC cluster should be able to allocate a set of VMs/nodes with these resources.

Note

The duet pipeline requires about 35GB of additional temporary genome reference files per read pair, so please ensure you have sufficient disk space available in your --work-dir.

You can edit resource requirements by referencing specific modules in the nextflow_override.config file in the biomodal script folder to accommodate available hardware resources. Please see examples in the following sections for more information on how to increase or decrease the resource requirements. Please note that the duet pipeline is less likely to run successfully if the minimum resources are too restrictive.

Elevated resource profiles
Each module file in the duet pipeline contains default resource settings in relation to CPUs, memory, and disk. These settings are intended to be sufficient for shallow sequencing runs where you have up to 50 million reads per sample per lane.

On deeper sequencing runs, you should invoke an elevated resource which will allocate additional resources to jobs. For the deepest sequencing runs in UMI-mode, it is also necessary to invoke a CLI parameter that will distribute the duplicate identification step across intervals/contig. The parameters to use are described in the table below:

Resource Profiles by Sequencing Depth
Reads per sample per lane

Profile

Additional parameter

Up to 50 million

Default

None

Up to 500 million

Deep_seq

--additional-profile deep_seq

Over 500 million

Super_seq and dedup_by_contigs parameter

--additional-profile super_seq --additional-params dedup_by_contigs=true

Note that the dedup_by_contigs parameter will distribute the deduplication stage across genomic intervals, prior to merging those intervals into a final deduplicated dataset. This parameter improves runtime of the deduplication stage on deeper sequencing runs.

Important

Invoking any of these profiles will require additional CPU, RAM, and disk resources to the duet pipeline. Please ensure you have sufficient storage and credit prior to starting any runs.

Limit local resources
If you have to limit the duet pipeline CPU and RAM resources for the local executor on a single machine, you can use the cpu_num and memory parameters in conjunction with the local or local_deep_seq profiles.

Note

Please note this is only intended to work with the local executor, so this may not have any effect if you are using HPC or cloud-based executors.

Example for constrained local machine (limited to 32 CPUs and 128GB RAM):

--additional-profile local_deep_seq --additional-params cpu_num=32,memory="128GB"
Import the pipeline with biomodal init
Before you start
Once your cloud or HPC environment is set up, you can import the duet pipeline and all required resources using the biomodal init command.

To get started, run the following:

biomodal init
This command will:

Download the latest version of the duet pipeline

Configure required reference files and software locations

Import the biomodal test dataset (RunXYZ)

Download and cache the required Docker, Apptainer or Singularity containers (images)

Prompt you to enable metrics sharing

Prepare the system for a successful test run and future analysis

Important

Ensure you have authentication set up with your cloud provider if using GCP or AWS. Terraform must also be reviewed and configured if you are using the setup method in the GCP or AWS Terraform documentation.

Warning

Please do not attempt to run biomodal run duet --test or biomodal run duet if you experienced any problems during the bootstrapping or biomodal init process.

biomodal init must always be successfully completed after a fresh install and after any manual update of the CLI and/or duet pipeline.

Please review Elevated resource profiles to ensure you allocate sufficient hardware resources relative to the number of reads per sample before running the duet pipeline.

Running the biomodal init command
During biomodal init, you will be prompted to:

Specify the duet pipeline installation location by setting the BIOMODAL_INSTANCE_DIRECTORY environment variable or provide the path when prompted.

Setting the BIOMODAL_INSTANCE_DIRECTORY environment variable ensures that the CLI uses the correct directory for all commands. Example

Your 'biomodal instance directory' (i.e., where your settings, pipeline, and test data are stored)
is currently set to /home/my-user/biomodal.
Do you want to change its location? [y/N]:
Alternatively, you can provide the path when prompted:

Your 'biomodal instance directory' (i.e., where your settings, pipeline, and test data are stored)
is not defined.
Do you want to set it to your current working directory (/home/my-user/biomodal)? [y/N]:
This defines where the CLI and pipeline components will be stored.

Note: when specifying a relative path, prefix the path with ./ or ../.

Specify your computing platform (cloud platform, HPC scheduler, or local machine). The following options are supported: - aws: Amazon Web Services - gcp: Google Cloud Platform - lsf: IBM Spectrum LSF - sge: Sun Grid Engine or Oracle Grid Engine - slurm: Simple Linux Utility for Resource Management - pbs: Portable Batch System - local: your local machine (note: we do not recommend this beyond testing, as most machines are not powerful enough to run the duet pipeline successfully)

Your computing platform is currently undefined.
Select your computing platform:
  - aws
  - gcp
  - lsf
  - sge
  - slurm
  - pbs
  - local
Enter choice:
Platform-specific setup

The next part of the setup depends on your chosen platform.


AWS
You are prompted for your AWS project settings:

Your cloud project ID is currently undefined. This is required for cloud-based platforms. It is the identifier for your project in the cloud provider's console.
Enter your cloud project ID: <your-project-id>

Your cloud region is currently undefined. This is required for cloud-based platforms.
Enter your cloud region: <your-region>

Your VPC ID is currently undefined. It is the identifier for your Virtual Private Cloud in AWS.
Enter your VPC ID: <your-vpc-id>

Your subnet ID is currently undefined. It is the identifier for your subnet within the VPC in AWS.
Enter your subnet ID: <your-subnet-id>

GCP

HPC (LSF, PBS, SGE, SLURM)

Local
Define where to store the biomodal genome reference files (e.g., human genome reference). These are large files that can be shared across all installs.


AWS
Use an S3 bucket location, starting with s3://.


GCP

HPC (LSF, PBS, SGE, SLURM)

Local
Define where to store reference files. These are large files that can be shared across all installs.
Enter your reference files location: <your-reference-files-location>
Define where to store the biomodal container images.


AWS
Use the URL of an ECR (Elastic Container Registry) repository

Define the location of the registry where to store images.
Enter your images registry location: <your-ecr-repository-URL>

GCP

HPC (LSF, PBS, SGE, SLURM)

Local
Define where to store the Nextflow work directory. This is where temporary data are saved to disk during a pipeline run.


AWS
Use an S3 bucket location, starting with s3://.


GCP

HPC (LSF, PBS, SGE, SLURM)

Local
Your Nextflow work directory is currently undefined.
It is where temporary data are saved to disk during a pipeline run. Please define it.
Enter the new work directory location: <your-work-dir-location>
Define your biomodal duet version. Default is 1.7.0.

Your biomodal duet version is currently undefined.
Do you want to use the default version (1.7.0)? [Y/n]:
Choose an error handling strategy

The default error strategy for biomodal pipelines is to fail-fast. (i.e., terminate the task immediately after the first failure.)
Do you want to change it to retry? (i.e., retry a task up to 10 times.) [y/N]:
Enable event and metrics sharing with biomodal

Telemetry:

If you enable optional telemetry sharing, you are helping biomodal improve
the CLI through non-sensitive usage metrics and faster support, while keeping
your data files and personal information private.

Would you like to share anonymous usage events with biomodal? This includes
actions like downloading and running the CLI. [y/N]:

Would you like to share anonymous metrics with biomodal? This includes metadata
about the results at the end of your run.
 [y/N]:
If enabled, performance events and/or metrics are shared to support ongoing improvements and help biomodal troubleshoot issues more effectively. No sample data is shared. For more information, please see Sharing event and metric data with biomodal.

At this stage you will see the following downloads:

Genome reference data (unless already downloaded)

Container images (unless already downloaded)

Pipeline software

Small test dataset

Once complete, the CLI will download all files and verify the setup. If any downloads are interrupted, you can clear the partial data and re-run biomodal init.

You’re now ready to proceed with a test run to confirm everything is working correctly.

Before starting a full run, it’s good practice to validate your parameters with a dry run:

biomodal run duet <options> --dry-run
Debugging commands
To get more output from a given command, there are 3 levels of logging available:

CLI Debugging Levels
CLI Flag

Log level

Meaning

-v

Warn

Shows handled errors or issues that did not stop execution

-vv

Info

Information about what the command is doing ‘behind the scenes’

-vvv

Debug

Outputs debug statements for troubleshooting

Expected output
Once you start a run (e.g. with biomodal run duet --test), you’ll see an output like this example in your terminal:

N E X T F L O W   ~  version 25.04.8
Launching /home/my-user/biomodal/pipelines/duet/1.6.0/main.nf [innovative_biomodal] DSL2 - revision: 4f37971176
executor > slurm (20)
[-        ] resolve_align:FASTQC_RAW                                          -
[4f/a0dc7d] resolve_align:PRELUDE (CEG9330132-19-01, L001)                    [100%] 1 of 1 ✔
[-        ] resolve_align:FASTQC_RESOLVED                                     -
[57/5ae712] resolve_align:BWA_MEM2 (CEG9330132-19-01, L001)                   [100%] 1 of 1 ✔
[-        ] resolve_align:SAMTOOLS_MERGE_LANES                                -
[-        ] resolve_align:PRESEQ                                              -
[22/9be245] bamlet:BAMLET (CEG9330132-19-01)                                  [100%] 1 of 1 ✔
[d6/f6704d] bamlet:QUALIMAP_BAMQC (CEG9330132-19-01)                          [100%] 1 of 1 ✔
[f4/641228] bam_stats_genome:TSS_BIAS (CEG9330132-19-01)                      [100%] 1 of 1 ✔
[-        ] bam_stats_genome:DEEPTOOLS_PLOTFINGERPRINT                        -
[71/195940] bam_stats_genome:PICARD_GCBIAS (CEG9330132-19-01)                 [100%] 1 of 1 ✔
[0f/309ff1] bam_stats_long_ctrl:LONG_CTRL_GENETIC_ACCURACY (CEG9330132-19-01) [100%] 1 of 1 ✔
[9e/0e7546] variant_calling:HAPLOTYPE_CALLER (CEG9330132-19-01)               [100%] 1 of 1 ✔
[-        ] variant_calling:ASM                                               -
[54/9b3ff2] mbias:GENOME_MBIAS (CEG9330132-19-01-CG-5-prime)                  [100%] 1 of 1 ✔
[c3/7ed34a] epiquant_genome:EPIQUANT_BAM2ZARR (CEG9330132-19-01-CG)           [100%] 1 of 1 ✔
[da/a2a9f6] epiquant_genome:MODALITY_EXPORT (CEG9330132-19-01_CG)             [100%] 1 of 1 ✔
[9b/455ecd] epiquant_genome:JOIN_ZARR_STORES (RunXYZ-genome-CG)               [100%] 1 of 1 ✔
[a7/b13087] epiquant_short_ctrl:EPIQUANT_BAM2ZARR (CEG9330132-19-01-CG)       [100%] 1 of 1 ✔
[f4/289061] epiquant_short_ctrl:MODALITY_EXPORT (CEG9330132-19-01_CG)         [100%] 1 of 1 ✔
[-        ] epiquant_short_ctrl:JOIN_ZARR_STORES                              -
[5d/fbf713] epiquant_long_ctrl:EPIQUANT_BAM2ZARR (CEG9330132-19-01-CG)        [100%] 1 of 1 ✔
[54/96c60c] epiquant_long_ctrl:MODALITY_EXPORT (CEG9330132-19-01_CG)          [100%] 1 of 1 ✔
[ad/b77521] epiquant_long_ctrl:JOIN_ZARR_STORES (RunXYZ-long_ctrl-CG)         [100%] 1 of 1 ✔
[ee/cefb10] summary:DQSPY (RunXYZ)                                            [100%] 1 of 1 ✔
[bc/797f3b] summary:PIPELINE_REPORT (RunXYZ)                                  [100%] 1 of 1 ✔
[af/86cc8e] summary:MULTIQC (RunXYZ)                                          [100%] 1 of 1 ✔
Completed at: 11-Aug-2026 11:26:14
Duration    : 25m 30s
CPU hours   : 3.6
Succeeded   : 20
Output directories overview
Outputs from the Nextflow pipeline get published to your cloud storage bucket or output directory, organised into a directories structure.

Top-level:

/path/to/your/instance/dir/test_data/duet/<duet_version>
Subdirectories:

Output Directories Structure
Folder

Description

Detail

nf-input

FASTQ input files

FASTQ files should be copied into this directory prior to launching the pipeline. Please note that all FASTQ files undergo analysis regardless of sample info in the meta file.

nf-work

Intermediate files, logs

This contains logs and temp data, organised by Nextflow job ID. This is useful for debugging.

nf-results

Final analysis outputs

This is the directory where the outputs of the pipeline are stored, organised by pipeline run, sample, pipeline module. This directory is described further below.

nf-work folder
This is the working directory for Nextflow where logs and files staged for downstream processes are stored. There will also be a directory that includes the pipeline version and the tags that you set when launching the pipeline.

The directory structure will comprise of hashes which match those displayed in Nextflow and which uniquely identify specific jobs launched by Nextflow. For example:

/path/to/your/instance/dir/test_data/duet/<duet_version>/nf-work/duet-1.6.0_2025-05-15_1656_5bp/01/af2b9a7434a6ca435b96c6b84cb9a2
This directory is useful for debugging the pipeline, examining logs and viewing the STDOUT from jobs. Inside this directory there will be subdirectories associated with each pipeline execution.

If the pipeline is running smoothly on your runs, you will rarely need to look in the nf-work directory. If a pipeline has completed successfully and you have no intention of resuming it with modified settings or examining logs, you can delete the contents of the associated subdirectory inside the nf-work directory.

nf-results folder
nf-results Directory Contents
Subdirectory

Contents

reports

Sample-level and multi-sample reports summarising information about the samples and controls

sample_outputs

Primary data files generated by the pipeline (described in more detail below)

controls

BAM files and quantification files associated with the methylated lambda and unmethylated pUC19 controls. These small files are analogous to the BAM files and quantification files generated for your samples and may be useful for familiarising yourself with the file formats. Note that there is an accompanying FASTA file for the controls in the reference file directory with the following name/location: ss_ctrls/v24/ss-ctrls-long-v24.fa.gz

diagnostics

Secondary outputs from the pipeline, including a parameters log recording the parameters that were used to execute the pipeline and more extensive metrics to support more detailed data investigations. If publishing of resolved FASTQ files is enabled, these files are also written to diagnostics/resolved_fastqs.

Key outputs
reports/summary_reports: aggregate QC reports of all samples

reports/sample_reports: HTML QC reports per sample

sample_outputs/bams: Deduplicated BAM files

sample_outputs/modc_quantification: quantification files reporting modified cytosines

sample_outputs/variant_call_files: VCF files

For a more detailed overview of the duet pipeline outputs and explanation of the formats, please see the Bioinformatics data interpretation guide.

Removing data from the temporary pipeline folders
The temporary pipeline folders created by the duet pipeline can be removed upon successful completion of the pipeline run. If a pipeline has completed successfully and you have no intention of resuming it with modified settings or examining logs, you can delete the contents of the associated subdirectory inside the nf-work directory. Please see Output directories overview or more details about the pipeline folder structure.

Checking your set up: Performing test runs
Before analysing your own data, it’s important to confirm that the pipeline is correctly installed and that your environment has been set up properly. The test runs below ensure that:

The duet pipeline and CLI are working as expected

Reference files and containers are accessible

Your compute environment has appropriate resources and permissions

Any issues with configuration, dependencies, or file paths are identified early

Run biomodal test
Important

You should run the following tests immediately after completing biomodal init. If the test fails, do not proceed with analysing your own data.

After biomodal init completes without errors, run the following to verify your setup:

biomodal run duet --test
Example output at the end of the test run:

Completed at: 10-Mar-2023 12:51:33
Duration : 45m 15s
CPU hours : 10.0
Succeeded : 21
If the test fails:

Check your internet connection, especially if you’re using cloud resources

Verify file paths in your cli_config.yaml are correct and accessible

Check authentication: rerun biomodal auth if credentials may have expired

Inspect logs in the nf-work directory for errors

Reach out to support@biomodal.com with the test output. Please include the output zip file of the biomodal get diagnostics command in your inquiry.

Run an example analysis with a test dataset (RunXYZ)
The RunXYZ dataset is a small, pre-configured test dataset provided by biomodal as part of the pipeline installation. It includes a minimal set of sample files and metadata to simulate a typical pipeline run. Running this test helps you verify that:

Your environment (local or cloud/HPC) is configured correctly

Required dependencies (e.g. Docker/Singularity, Nextflow) are working

Reference data and container images are accessible

Your CLI config (e.g. cli_config.yaml) and nextflow_override.config are valid

File paths and permissions are correctly set up

This test typically takes 30-60 minutes depending on your environment. It requires significantly fewer resources than a full pipeline run and does not generate large intermediate or final files.

To run the test, enter the following command, ensuring you replace /path/to/your/instance/dir/ with the correct instance directory, and <duet_version> with the version of the duet pipeline you installed:

biomodal run duet \
  --input-path /path/to/your/instance/dir/test_data/duet/<duet_version>/nf-input \
  --output-path /path/to/your/instance/dir/test_data/duet/<duet_version>/nf-results \
  --run-name CEGX_RunXYZ \
  --tag CEGX_RunXYZ \
  --additional-params lib_prefix=CEG9330132-19-01_S12_L001 \
  --mode 5bp
Once completed, check the nf-results directory for output files and reports. This confirms that your system is ready to analyse your own data.

You can optionally use the --dry-run flag to perform a dry run of the pipeline without executing any jobs, which is useful for validating your configuration and parameters. Note that the --dry-run flag cannot be used in conjunction with the --test flag.

Please note that this manual test script will allow resuming the test analysis if/when it is interrupted.

Important

Make sure biomodal init has completed before running this command. If the dataset wasn’t downloaded or configured correctly, re-run biomodal init.

Test with larger GIAB dataset (Optional)
To simulate real-world conditions, biomodal recommends testing the pipeline with a larger publicly avaiable duet dataset from Genome In A Bottle (GIAB).

Important

This test will incur additional runtime and/or storage costs, particularly if run on cloud infrastructure. Ensure that your cloud environment has sufficient resources and budget allocated before starting the GIAB test.

Download the GIAB dataset (either +modC or evoC) which can be found here: https://biomodal.com/kb_articles/demo-data-instructions

Run the duet pipeline:

biomodal run duet \
  --input-path /path/to/your/giab/data \
  --output-path /path/to/your/output \
  --additional-profile deep_seq \
  --tag giab_demo_data \
  --mode <5bp|6bp>
The mode selected should be 5bp (for +modC) or 6bp (for evoC) dependent on the demo data selected.

Troubleshooting and optimisation
This section outlines common issues and performance optimisation strategies.

Important

If you encounter issues during a pipeline run, please contact support@biomodal.com. Please include the zip file from the biomodal get diagnostics command when contacting support.

Reduce disk usage
Output CRAMs instead of BAMs
The duet pipeline outputs sequence alignments as BAM files by default but offers the option to output genome sequence alignments as CRAM files. CRAMs will be output with a reference genome FASTA (which is required to read CRAMs). CRAMs save ~40% disk space compared to BAMs. To publish CRAMs instead:

--additional-params publish_crams=true
Resuming a disrupted pipeline
If your run was interrupted, rerun the exact same command with:

--resume
This might be useful if your terminal session is accidentally terminated, such as by a break in network connectivity. Please ensure that you use the same parameters as the previous pipeline when resuming.

Automatically clean up temporary work directory files after a successful run
You can set the cleanup = true flag in nextflow_override.config to delete all files associated with a run in the work directory when the run completes successfully (default: false).

Warning

This option will prevent the use of the --resume feature on subsequent executions of that pipeline run.

Warning

This option is not supported for remote work directories, such as Amazon S3 and Google Cloud Storage.

Running the duet test dataset manually (without --test)
The biomodal run duet --test command is a convenient way to run the duet pipeline with a test dataset and default parameters to test your installation. In test mode, the CLI uses a fixed run name (RunXYZ), generates a timestamp-based tag automatically, and derives the input, output, and work directory locations from your biomodal CLI configuration.

On some systems (for example, shared HPC clusters), these built-in defaults may not be suitable: you might need to choose an alternative work directory or output location because the default directory does not have sufficient disk space or the correct permissions.

To run the test dataset manually, without using the --test flag, start from the command shown in the Run an example analysis with a test dataset (RunXYZ) section. Then apply the following customisations:

Choose a writable temporary directory for the pipeline results and use it for --output-path, for example: --output-path /path/to/your/temporary/directory/nf-results

Specify an explicit work directory that you can write to by adding: --work-dir /path/to/your/writable/work/dir

Optionally customise the --run-name and --tag to include your username, for example: --run-name ${USER}_test and --tag ${USER}_test

Example with these customisations:

biomodal run duet \
  --input-path /path/to/your/instance/dir/test_data/duet/<duet_version>/nf-input \
  --output-path /path/to/your/temporary/directory/nf-results \
  --run-name ${USER}_test \
  --tag ${USER}_test \
  --additional-params lib_prefix=CEG9330132-19-01_S12_L001 \
  --mode 5bp \
  --work-dir /path/to/your/writable/work/dir
Updating the biomodal pipeline
This section explains how to check for new versions of the duet pipeline.

Important

Updating the pipeline may require super-user admin privileges depending on your system setup. Please check with your system administrator if you are unsure.

Using the CLI to update the pipeline
To check for available duet pipeline versions, run the following:

biomodal list duet
This will list all available versions of the duet pipeline software. Please be aware that some may be older than your current local version.

Important

Version 2.0.0 and later of the biomodal CLI is only compatible with duet pipeline version 1.5.0 and later.

To install a specific version of the duet pipeline software please run:

biomodal download duet --version <version>
This updates containers, reference files, and test data for the selected version. For more information, please see Import the pipeline with biomodal init.

Note

This will overwrite the local files for the specified version. Other installed versions will not be affected.

To update to the latest version of duet, and change your local settings, you can also run:

biomodal init
This updates any updated containers, reference files, and test data for the selected version. For more information, please see Import the pipeline with biomodal init.

Note

For information about upgrading from v1 to v2 of the biomodal CLI, please see Migrating from biomodal CLI v1 to v2.

Advanced analysis features
CHG and CHH modification calling
By default, the pipeline calls modified cytosines in CpG context only. However, the pipeline includes the capability to call modified cytosines at CHG and CHH sites (where H is the IUPAC disambiguation code representing a DNA nucleotide other than G). To invoke CHG and CHH modification calling, add the following flag when launching the pipeline:

--chg-chh-contexts
Mapping Quality Filtering
By default, the duet pipeline discards reads from the BAM file with a MAPQ (Mapping Quality) score of 1. However, you can adjust the stringency of this filter as needed.

To include all reads regardless of mapping quality:

--additional-params bamlet.min_map_qual=0
To retain only reads in the BAM with MAPQ >=20, thereby discarding lower-confidence mappings:

--additional-params bamlet.min_map_qual=20
The pipeline also supports more stringent MAPQ filtering specifically for reads used in epigenetic quantification. For example, to keep reads in the BAM with MAPQ >=1 but restrict epigenetic quantification to reads with MAPQ >=20:

--additional-params bamlet.min_map_qual=1,epiquant.min_map_qual=20
Resolved Base-quality Assignment and hmC Quality Filtering
Choosing the resolved base-quality assignment method
During resolution, the pipeline assigns a quality score to each resolved base. By default, prelude.phred is set to auto. In this mode, the pipeline uses Q-tables except when processing NovaSeq X data in mosaic_6bp mode, when it uses a Q-model.

Q-tables assign resolved base-quality scores using lookup tables. Q-models take account of additional factors, including read cycle, proximity to the fragment end, and proximity to resolution errors. This enables Q-models to assign more accurate scores to low-quality bases so that possible errors can subsequently be filtered.

You can override the automatic selection with one of the following values:

qmodel
Use a Q-model for resolved base-quality assignment.

qtable
Use Q-tables for resolved base-quality assignment.

min
Assign each resolved base the lower of the two instrument-reported quality scores for the original-strand and copy-strand bases.

For example, to require Q-model assignment:

--additional-params prelude.phred=qmodel
To require Q-table assignment:

--additional-params prelude.phred=qtable
To use the minimum instrument-reported quality:

--additional-params prelude.phred=min
Filtering low-quality hmC calls
The pipeline can exclude low-quality hmC calls from methylation quantification using the epiquant.min_hmc_quality parameter. An hmC call with a quality score below the configured threshold is not included in hmC quantification.

By default, the parameter is set to -1, which enables platform-specific automatic behaviour:

For NovaSeq X data processed in mosaic_6bp mode, the pipeline applies a minimum hmC quality score of 20.

For all other sequencing platforms and assay modes, no hmC quality filter is applied.

To apply a minimum hmC quality score of 20 explicitly:

--additional-params epiquant.min_hmc_quality=20
To disable hmC quality filtering, including the automatic filter for NovaSeq X mosaic_6bp data:

--additional-params epiquant.min_hmc_quality=0
An explicit positive threshold can be used with any quality-assignment method, but hmC quality filtering is intended to be used with Q-models because they provide more accurate quality scores for low-quality resolved bases.

Epigenetic Quantification Options
Epigenetic Quantification Output Formats
In addition to the zarr store, the duet pipeline is able to produce four types of plain-text epigenetic quantification outputs; bedmethyl, cxreport, bismark or bedgraph. The default is to produce cxreport, but any combination can be requested. To produce cxreport and bismark:

--quantification-output cxreport,bismark
Limit epigenetic quantification to primary chromosomes
By default, the duet pipeline will quantify epigenetics at each CG context present on contigs included in the primary assembly BED (if the species has an available primary assembly BED). In GRCh38 Human reference this includes unlocalised scaffolds (e.g. chr1_KI270706v1_random). To exclude these scaffolds from epigenetic quantification (note they will still be present in the BAM):

--additional-params epiquant.primary_chromosomes_only=true
Include SNVs in CG coverage
By default, the pipeline counts total coverage at a reference CG position as the number of Cs (modified or unmodified) at a given position. However, you can optionally include A, G and T base calls in total coverage:

--additional-params modality.export.only_c_in_coverage=false
Note the total coverage in methylation quantification outputs will be used as the denominator to calculate percentage methylated/hydroxymethylated.

Output uncovered CG contexts
By default any reference CG contexts which are uncovered in a given sample will be omitted from the plain-text quantification outputs. To include zero-coverage CG contexts in quantification outputs:

--additional-params modality.export.skip_rows_zero_counts=false
Fragmentomics
From duet pipeline version 1.7.0, the pipeline generates fragmentomics outputs that summarise the fragment length distribution and the fragment end motifs observed in each sample. These measures are widely used in cell-free DNA applications, where fragmentation patterns carry information about the tissue and cell type of origin.

Multi-sample fragmentomics zarr stores
The pipeline produces a multi-sample fragmentomics zarr store by default. This store contains statistics on 5-base or 6-base fragment end motifs and on fragment lengths for every sample in the run, combined into a single object.

The multi-sample fragmentomics zarr store is compatible with biomodal’s modality XPLR tertiary analysis suite, so it can be loaded directly for exploration and comparison across samples without any intermediate conversion.

Plain-text fragmentomics exports
As an alternative to the multi-sample zarr store, the fragmentomics workflows can export per-sample fragment-length and end-motif data as plain text. These are single-sample outputs and are intended for use in custom downstream analysis or in tools that do not read zarr stores.

The plain-text exports are not generated by default. To enable them:

--additional-params run_by_default.modality_fragmentomics_export=true
Generating fragmentomics outputs from existing BAM files
If you have BAM files from an earlier execution of the duet pipeline, you can generate the new fragmentomics outputs from them without re-processing the data from FASTQ files. To do this, use the BAM entry point described in Starting the pipeline from BAM files.

If you want to generate fragmentomics zarr stores and nothing else, you can disable the other processes downstream of the BAM entry point, leaving only the fragmentomics modules enabled:

--additional-params alert_missing_inputs=false,call_germline_variants=false,run_by_default.qualimap_bamqc=false,run_by_default.tss_bias=false,run_by_default.picard_gcbias=false,run_by_default.epiquant_mbias=false,run_by_default.epiquant_zarr=false,run_by_default.pipeline_report=false
Note that alert_missing_inputs=false is required whenever your input directory contains BAM files but no FASTQ files, in order to circumvent the validation check that expects to find FASTQ files.

Variant Calling and Variant Associated Methylation
The duet pipeline can call germline variants using GATK HaplotypeCaller, DeepVariant, or both callers in parallel. It can also call somatic variants using GATK Mutect2.

Additionally, an Allele Specific Methlation (ASM) module can be activated which will evaluate each heterozygous germline variant for the presence of methylation differences between the two alleles.

Germline Variant Calling
By default, germline variant calling is performed on each sample individually using GATK HaplotypeCaller, generating a separate VCF file for each sample.

DeepVariant is available as an alternative germline variant caller and uses a model trained on duet data. To use DeepVariant instead of GATK, add the following parameter when launching the pipeline:

--additional-params variant_caller=deepvariant
You can also run GATK and DeepVariant in parallel for the same samples, enabling their output VCFs to be compared:

--additional-params variant_caller=both
Germline variant calling can be deactivated by adding the following parameter when launching the pipeline.

--additional-params call_germline_variants=false
Joint Variant Calling
The pipeline also supports joint variant calling across multiple samples. Joint variant calling can be activated by adding the following parameter when launching the pipeline:

--use-gvcf
This will cause the GATK HaplotypeCaller to generate per-sample gVCF files (instead of VCF files) which will then be consolidated via GATK GenomicsDBImport followed by joint genotyping using GATK GenotypeGVCFs.

Allele Specific Methylation
The Allele Specific Methylation (ASM) module can be activated to evalute each heterozygous germline variant for the presence of methylation differences between the two alleles. The ASM module is disabled by default, but can be activated by adding the following parameter when launching the pipeline:

--compute-asm
To perform ASM calling, variants will be ‘atomized’ using bcftools norm so that complex variants are decomposed - i.e. MNVs will be split into consecutive SNVs. An ASM file will be generated for each sample.

If the --compute-asm parameter is combined with the --use-gvcf parameter described above, an ASM file will still be generated for each sample, but ASM calling will be performed using the atomized outputs from joint variant calling. A subsequent step will combine per-sample ASM calls into a single file.

Somatic Variant Calling
The pipeline also supports somatic variant calling which is performed using GATK Mutect2 followed by GATK-recommended filtering using FilterMutectCalls. This is performed in the “tumour-only” mode of Mutect2 (i.e. it is not run using pairing of a tumour / matched normal).

Somatic variant calling can be activated by adding the following parameter when launching the pipeline.

--additional-params call_somatic_variants=true
The filtering of somatic variants using FilterMutectCalls happens by default if somatic variant calling is activated, but filtering can be disabled by adding the following parameter when launching the pipeline:

--additional-params filter_somatic_variants=false
Subsampling
If you wish to subsample the reads in your sample prior to processing (such as to ensure equal numbers of reads in each sample for inter-library comparison purposes), then this is possible by adding the following parameter and indicating the maximum number of reads that you want to retain on a single lane for a single sample:

--additional-params subsample=50000000
Important

This subsampling is performed per sample, per lane, so in the above example, if there were 4 lanes, then this would limit the processing to 50M reads per sample per lane, so 200M reads in total per sample.

Default Reference Genome (GRCh38Decoy)
By default the duet pipeline will align against a reference file containing the human reference genome GRCh38, common decoy contigs, and the sequences of the spike-in controls supplied with the kit.

Alternative Supported Reference Genomes
It is also possible to run the pipeline relative to other available reference genomes by downloading the preferred reference bundle from biomodal. For example, the GRCm39 mouse reference genome can be downloaded as follows:

biomodal list reference_genome
biomodal download reference_genome GRCm39
Note

You can optionally specify the output directory for the downloaded reference genome files, using the -o or --output flag. Example: biomodal download reference_genome GRCm39 -o /path/to/output. The output can also be a supported cloud URI. Without the flag, files go under the configured computing_platform.reference_files_location, in a version-and-genome subdirectory.

All reference genomes available from biomodal include the sequences of the spike-in controls supplied with the kit.

Then the following flag can be used to invoke this reference genome when launching the pipeline:

--reference-genome-name GRCm39
Alternatively you can create your own reference genome by following the instructions in the make reference genome documentation.

Mouse Reference Genomes
The following mouse reference genomes are available to download from biomodal:

GRCm39 (2020): mouse genome assembly GRCm39/mm39 with spike-in controls. See GRCm39 for more information.

GRCm38p6 (2017): final patch version of GRCm38, incorporating cumulative patch updates into the primary assembly, and with spike-in controls. Use this reference for studies requiring compatibility with legacy GRCm38 tools and datasets. See GRCm38p6 for more information.

Alternative Human Reference Genomes
The following alternative human reference genomes are available to download from biomodal:

hg19Decoy (2009): human reference genome GRCh37 with common decoy contigs and spike-in controls. See hg19Decoy for more information.

T2T_CHM13v2 (2022): human reference genome T2T CHM13v2 with spike-in controls. See T2T_CHM13v2 for more information.

Reference Genomes for Other Species
The following alternative reference genomes are available to download from biomodal:

mRatBN7 (2020): rat genome assembly with spike-in controls. See mRatBN7 for more information.

Bos_taurus_ARS_UCD_v1-3 (2018): cow genome assembly with spike-in controls. See Bos_taurus_ARS_UCD_v1-3 for more information.

Ovis_aries_ARS_UI_Ramb_v3-0 (2023): sheep genome assembly with spike-in controls. See Ovis_aries_ARS_UI_Ramb_v3-0 for more information.

GRCz11 (2017): zebrafish genome assembly with spike-in controls. See GRCz11 for more information.

PDX (Patient-Derived Xenograft) Reference Genomes
The following PDX reference genome is available to download from biomodal:

PDX_GRCh38Decoy_GRCm38p6 : human reference genome GRCh38 with common decoy contigs and mouse reference genome GRCm38p6 with spike-in controls.

In this PDX reference genome, human and mouse sequences have been combined into a single reference genome, including decoy contigs and spike-in controls. Mouse contigs have been prefixed to distinguish them from human contigs and have been excluded from the primary assembly bed file.

This reference genome is suitable for analysing PDX samples, where both human and mouse sequences may be present. Reads that align to the mouse genome will be treated like decoy contigs and excluded from downstream analysis; only reads that align to the human genome will be used for epigenetic quantification and variant calling.

Processing individual samples
Due to resource constraints, there may be a need to process individual samples in the duet pipeline. This will require a smaller amount of CPU and RAM resources as you will analyse each sample separately. You can use the lib_prefix parameter when executing the duet pipeline to specify the prefix of the library to process. You can add the prefix to the --additional-params parameter to your biomodal run duet command as per this example:

--additional-params lib_prefix=SAMPLE1_L001
Enable generation of the FASTQC report
By default the FASTQ report is not generated in the duet pipeline. To enable generation of the report on your raw FASTQ files, please add the following parameter to biomodal run duet when launching the pipeline:

--additional-params run_by_default.fastqc.raw=true
Publish resolved FASTQ files
The pipeline passes resolved FASTQ files to the aligner as an intermediate step. These files are large, so from duet pipeline version 1.7.0 they are not published by default.

If you need the resolved FASTQ files for custom or alternative downstream analyses, you can publish them to diagnostics/resolved_fastqs using:

--additional-params publish_by_default.prelude=true
Enabling this option will substantially increase the output footprint of the pipeline run.

Fragment-length-aware deduplication
Fragment-length-aware deduplication has been available as an experimental feature since duet release 1.5.0. Following positive customer feedback, it is enabled by default from duet release 1.7.0.

This approach uses fragment-length information inferred when the pipeline identifies and removes the hairpin from fragments that are shorter than the number of sequencing cycles. The inferred 3’ break point is used alongside the 5’ alignment position during duplicate identification. Reads with the same 5’ alignment position but different 3’ break points can therefore be identified as separate original molecules rather than duplicates. This reduces over-deduplication, increases the proportion of usable bases, and can increase coverage.

When processing data containing UMIs, UMI-aware deduplication automatically takes precedence over fragment-length-aware deduplication. You do not need to disable fragment-length-aware deduplication before enabling UMI processing.

If you want to disable fragment-length-aware deduplication and identify duplicates using only the 5’ alignment position, add the following parameter when launching the pipeline:

--additional-params fragment_length_dedup=false
Enable post-resolution hard trimming
This mode can be used to trim a fixed number of bases of either the beginning or the end of all resolved reads before they are passed on to alignment.

This mode can be activated using the following examples:

Hard-trim 5 bases from the end of the read after resolution:

--additional-params prelude.rr_back_trim=5
Hard-trim 2 bases from the beginning of the read after resolution:

--additional-params prelude.rr_front_trim=2
Increase resolvable bases
You can increase the number of resolvable bases by reducing the number of resolved N’s arising from error suppression. This mode, if activated, uses redundancy in the resolution rules, combined with an examination of quality scores, to resolve implausible pairings that would otherwise be error suppressed. For example, the only non-error-suppressed resolution rule that features an A on R1, is the (A, A) resolution rule that resolves to an A. If there is a high quality A on R1, but a low-quality implausible pairing on R2, then we can assume that the lower quality implausible pairing on R2 is an error, trust the high-quality A on R1, and can resolve the pairing to an A.

--additional-params prelude.fix_mismatch_in_redundant_pairs=true
Target enrichment
Overview
The biomodal duet pipeline includes a mode for processing data generated using targeted panels. The analysis pathways for processing targeted data are slightly different because the pipeline calculates targeted metrics and makes use of additional reference files describing the bait and target regions associated with the target panel being used.

Processing data using a supported target panel
Relevant reference files for the following target panels are available by default:

Twist Pan-cancer Methylation Panel

Twist Human Methylome Panel

A targeted analysis for either of these panels can be achieved by passing the following parameters to the biomodal run duet command.

Targeted Analysis Parameters
Parameter

Description

targeted

Use to enable targeted analysis

targeted-panel

For the Twist Alliance Pan-cancer Methylation Panel set to: twist_cancer. For the Twist Human Methylome Panel set to: twist_methylome

Here is an example biomodal run duet command with these additional parameters passed in:

biomodal run duet \
  --input-path /path/to/your/input/files \
  --output-path /path/to/your/output/files \
  --run-name [name_for_run] \
  --tag [date_time_or_other_tag] \
  --mode <5bp|6bp|mosaic_5bp|mosaic_6bp> \
  --additional-profile deep_seq \
  --targeted \
  --targeted-panel twist_cancer
For any other target panels, it is still possible to perform a targeted analysis, but it is necessary to generate relevant reference files first. The remaining instructions describe how to generate the necessary reference file for alternative target panels and how to launch the pipeline in these circumstances.

Processing data using alternative target panels
Three additional files are required when running the duet pipeline in targeted mode with alternative target panels. These are the bait and target interval files and a BED file containing the target coordinates. The target and bait intervals are used by gatk CollectHsMetrics to calculate target metrics including target coverage and target enrichment. The BED file is used to filter methylation and variant calls down to the targeted regions of interest.

Generating bait and target interval files
Bait and target interval files are generated from BED files containing bait and target coordinates with the tool picard BedToIntervalList as shown below:

# Make probes intervals
picard BedToIntervalList I=probes.bed \
O=reference_probe.intervals \
SD=reference.dict

# Make targets intervals
picard BedToIntervalList I=targets.bed \
O=reference_targets.intervals \
SD=reference.dict
Note that this command should be run independently of the biomodal duet CLI in an environment with picard available.

This process requires an additional genome dict file which is created from a FASTA file with your reference genome of interest:

picard CreateSequenceDictionary \
R=reference.fasta \
O=reference.dict
If you are working with the reference files provided with the pipeline, then you can obtain a genome dict file from the following locations in the reference file directory:

Human: duet/duet-ref-1.1.0/reference_genomes/GRCh38Decoy/GRCh38Decoy.dict

Mouse: duet/duet-ref-1.1.0/reference_genomes/GRCm39/GRCm39.dict

Launching the duet pipeline in targeted mode
You should use the same profiles and commands when launching the duet pipeline in targeted mode as you would when running the duet pipeline in non-targeted mode, except that there are additional parameters and file paths that need to be supplied as key-value pairs using the --additional-params option when running the pipeline in targeted mode.

Targeted Mode Parameters
Parameter

Description

targeted

Use to enable targeted analysis

targeted_bait

The path to the bait interval file generated from the steps described above

targeted_target

The path to target interval file generated from the steps described above

targeted_bait_bed

The path to bed file with bait coordinates

These additional parameters should be supplied as key-value pairs to the biomodal run duet command when launching the pipeline by using the --additional-params option, as in the following example:

biomodal run duet \
  --input-path /path/to/your/input/files \
  --output-path /path/to/your/output/files \
  --run-name [name_for_run] \
  --tag [date_time_or_other_tag] \
  --mode <5bp|6bp|mosaic_5bp|mosaic_6bp> \
  --additional-profile deep_seq \
  --targeted \
  --additional-params targeted_bait=[path_to_file],targeted_target=[path_to_file],targeted_bait_bed=[path_to_file]
Automation
You can automate the auth and init stages of the biomodal CLI for CI and test purposes.

“biomodal auth” stage
When running a biomodal auth command you can optionally pass in username and password credentials using the command line flags below:

auth                                Login to biomodal
   -u | --username <email>           username
   -p | --password <password>        password
Username and passwords can also be passed in as environment variables BIOMODAL_USERNAME and BIOMODAL_PASSWORD. Environment set variables will always take precedence over CLI applied variables, so please bear this in mind if using this method.

If you have biomodal credentials through your organisation, please use those credentials to log in.

If you need to register for a new account, visit: https://app.biomodal.com/auth/pages/register/public.

If you have forgotten your password, you can reset it here:.

If you have any problems accessing your biomodal account, please contact us at support@biomodal.com.

Reference genome pipeline
You can download the reference genome pipeline from the biomodal CLI. The reference genome pipeline is used to create new reference genomes for the duet pipeline. The reference genome pipeline is a separate pipeline from the duet pipeline and is not required to run the duet pipeline using the default reference genomes provide by biomodal.

Checking available reference pipeline versions
The reference pipeline is not downloaded during a new biomodal software install by default. To download the files necessary to run the reference pipeline, compatible version(s) of the reference pipeline must be downloaded. To view the list of reference pipeline versions available/compatible that can be downloaded in the next step, run the following command:

biomodal list make_reference
Reference pipeline download
This step will download and set up the necessary files and scripts to run the reference pipeline.

To download a new version of the reference genome pipeline, run the following command:

biomodal download make_reference --version <version>
The version number should be the version you want to download. You can find the available versions by running the biomodal list make_reference command.

Please note that if you have already downloaded a version of the reference genome pipeline, downloading an update of the duet pipeline will download updates the reference pipeline should this be required.

duet and reference pipeline version compatibility
The reference pipeline is only compatible with specific versions of the duet pipeline:

duet and reference pipeline version compatibility
duet Pipeline Version

Reference Pipeline Version

v1.5.0

v1.0.5

v1.6.0

v1.1.0

v1.7.0

v1.1.0

Make new reference genomes
Running the reference genome pipeline
To make new reference genomes using the reference genome pipeline, run the following command:

biomodal run make_reference \
   --input-path <your-input-path> \
   --output-path <your-output-path> \
   --species <reference-genome-species> \
   --reference-genome-name <reference-genome-official-name>
Reference Make Parameters (all required)
Parameter

Description

--input-path (-i)

Path to the reference genome gzipped FASTA file (e.g. .fa.gz or .fasta.gz) (local path or bucket URL)

--output-path (-o)

Output directory (local path or bucket URL) where the reference genome files will be written

--species

Reference species binomial name, e.g. Homo_sapiens, Mus_musculus

--reference-genome-name

Genome Reference Consortium official name, e.g. GRCh38Decoy, GRCm39

All four parameters above are required. The following optional flags are also available:

Optional flags
Flag

Description

--tag

Tag to identify the pipeline run (defaults to make_reference_YYYYMMDD_HHMMSS if not provided)

--work-dir

Path to the directory where the workflow’s temporary data is stored (defaults to computing_platform.nextflow_work_directory_location from your config)

--dry-run

Validate the setup and print the command without running the pipeline. Cannot be used with the --test flag.

--test

Run the pipeline with test parameters to verify your setup

Note

The reference genome name cannot contain spaces or the . (full stop/period) character, but can contain underscores and hyphens.

The reference pipeline will not write directly to the central duet pipeline reference location, but will write to a staging location specified in the --output-path parameter. This enables manual verification of the output before moving it to the reference location. And it prevents the pipeline from needing write access to the reference location.

Reference genome input and output files requirements
Reference genome input file requirements
To run the pipeline on a new species, it is necessary to generate new reference files by running the reference file pipeline. This takes a gzipped FASTA file for the reference genome.

With the exception of the new FASTA reference genome file, all of the files above are supplied with the duet pipeline and are assumed to have been downloaded and unpackaged according to the instructions supplied. These files will be automatically detected when the Alternative Reference Genome Pipeline is run.

The reference genome for the species required should be obtained from an appropriate source, e.g. the Genome Reference Consortium or by searching the Ensembl or EnsemblPlants genomes database.

When you have downloaded the gzipped FASTA file, please provide the full location and filename in the --input-path parameter. The pipeline will automatically detect the file and use it to generate the reference genome.

Some further notes about preparing the FASTA reference genome:

Some sources supply reference genomes in FASTA format but not gzipped, for example inside a zip bundle with some metadata files. In these cases, you will need to gzip your FASTA file before you can use it as an input to the reference genome pipeline by running gzip /path/to/my/reference.fasta.

The contig names inside the FASTA file (the lines that start with the > character) are important since they are used inside the duet pipeline. Sometimes these contigs have long names; so that the duet pipeline can run effectively, you will need to either rename these contigs to match those you add to the genome config file or supply a mapping to map the long name to the names you supply in the config. For example, your contig name might be >NC_044371.1 Cannabis sativa chromosome 1, cs10, whole genome shotgun sequence and you might want to rename it to >chr1 so that you can just add chr1 to the list of contigs in the genome config file.

Make sure the contigs in the reference FASTA contain what you expect:

Not all reference downloads contain the mitochondrial chromosome, which might be important for your analysis.

There may be other contigs that are needed for your reference that are downloaded separately, such as the chloroplasts for a plant genome.

Many references contain unmapped scaffold contigs; these may be important but should probably be excluded from the list of contigs you supply in the genome config file.

You can inspect the contigs by running grep ">" /path/to/my/reference.fasta.

Reference genome output file locations
The output files will be stored in the location specified by the --output-path parameter above. Here you will find the following top-level outputs:

Reference Output Top-Level Files and Directories
Location

Description

reference_genomes/<reference-genome>

Reference genome output files (see below)

<reference-genome>.config

Generated config snippet for the new reference genome (see Reference genome config file below)

In the reference genome output location, the files are:

Reference Genome Output Files
Location

Description

<reference-genome>-ss-ctrls-<ctrls>.fa.gz

Combined reference genome and controls FASTA

<reference-genome>-ss-ctrls-<ctrls>.fa.fai

Combined reference genome and controls FASTA index

<reference-genome>-ss-ctrls-<ctrls>.dict

Sequence dictionary for the combined reference genome and controls

<reference-genome>-ss-ctrls-<ctrls>.bwamem2-index.tar.gz

BWA-MEM2 alignment index for the combined reference genome and controls FASTA

<reference-genome>.fa.gz

Reference genome FASTA (without controls)

<reference-genome>.fa.fai

Reference genome FASTA index (without controls)

<reference-genome>.dict

Sequence dictionary for the reference genome (without controls)

<reference-genome>.bed

BED file containing reference genome contig definitions

<reference-genome>.chrom.sizes

List of reference genome contig sizes

<reference-genome>.chroms.txt

List of reference genome contig names

<reference-genome>_primary_assembly.bed

Primary assembly BED for reference genome. This will be exactly the same as the reference genome bed, except for human, mouse or zebrafish

After the pipeline has run successfully, the reference genome files, and a set of existing prelude q-tables files and controls, should be copied to the shared reference genomes folder where the existing genomes are held. This is the same location as the default reference genomes provided when you installed the duet pipeline (<default bucket/folder location of your pipeline data>/reference_files/). Example using GCP storage bucket:

Set the relevant reference genome version
REF_VERSION=1.1.0
Set your new reference genome name
NEW_REF_GENOME=Ptrichocarpa_v4-1
Set the source controls, this is where you copy existing prelude q-tables and controls from, for example the default human reference genome
SOURCE_CONTROLS=GRCh38Decoy
The --output-path you passed to 'biomodal run make_reference' (where the new reference genome was written)
OUTPUT_PATH=gs://bucket-name/reference-output-folder
Your shared reference files location, where the duet pipeline reads reference genomes from
REFERENCE_FILES_LOCATION=gs://bucket-name/reference_files

Copy the reference genome files to the shared reference genomes folder
gcloud storage cp --recursive \
 "${OUTPUT_PATH}/reference_genomes/${NEW_REF_GENOME}/*" \
{REFERENCE_FILES_LOCATION}/${REF_VERSION}_${NEW_REF_GENOME}/duet/duet-ref-${REF_VERSION}/reference_genomes/${NEW_REF_GENOME}/

Copy existing prelude q-tables to the new reference genome folder
gcloud storage cp --recursive \
{REFERENCE_FILES_LOCATION}/${REF_VERSION}_${SOURCE_CONTROLS}/duet/prelude \
{REFERENCE_FILES_LOCATION}/${REF_VERSION}_${NEW_REF_GENOME}/duet/

Copy existing controls to the new reference genome folder
gcloud storage cp --recursive \
{REFERENCE_FILES_LOCATION}/${REF_VERSION}_${SOURCE_CONTROLS}/duet/duet-ref-${REF_VERSION}/ss_ctrls \
{REFERENCE_FILES_LOCATION}/${REF_VERSION}_${NEW_REF_GENOME}/duet/duet-ref-${REF_VERSION}/
The spike-in controls are not produced as a separate output of this pipeline; they are merged into the combined <reference-genome>-ss-ctrls-<ctrls>.* files listed above. The standalone ss_ctrls control files and prelude q-tables that the duet pipeline also expects are taken from your existing reference install in the copy step above (they are identical across reference genomes).

Reference genome config file
Once the pipeline has been run successfully and outputs checked, the reference genome directory (i.e., <output-path>/reference_genomes/<reference-genome>) should be copied to the reference_genomes folder where the existing genomes are held.

The CLI will generate a config file template. The alternative reference can be used by providing a set of specified fields to the pipeline in the correct format, for example:

params {
  genomes {
    '<<ref_genome>>' {
        contigs          =    '<<list-of-contigs>>'
        mapping          =    false
        autosomes        =    '<<list-of-autosome-contigs>>'
        mitochondria     =    '<<mitochondrial-contig>>'
        primary_assembly_bed = "<<ref_genome_path>>/duet/duet-ref-<<ref_pipeline_version>>/reference_genomes/<<ref_genome>>/<<ref_genome>>_primary_assembly.bed"
        variant_intervals =   false
        target_intervals =    false
        species          =    '<<species>>'
    }
  }
}
This reference genome template file should be edited to include the correct sections for the new reference genome. For any new reference genome, you will need to define these parameters as follows:

Reference Genome Configuration Parameters
Field

Description, Usage and Optionality

contigs

A list of chromosomes. This is used: (1) during methylation quantification as a specification of the primary chromosomes over which summary methylation quantification metrics should be calculated: mean CpG methylation rates will be calculated for each chromosome in this list; (2) during variant calling as a specification of the ‘large’ primary assembly contigs. This information is used to support parallelisation of variant calling processes: variant calling will be performed separately in parallel for chromosomes in this list. Variant calling on any other contigs (such as alt contigs or decoy sequences) will be performed in one further parallel step.

mapping

A regular expression that can be specified to combine methylation quantification summary statistics from contigs that have a common prefix. If the regular expression matches a contig name, then quantification statistics from that contig will be attributed to the first matching group returned when the regular expression is applied to the contig name. For example, the regular expression "([^_]+)_.+" (i.e. multiple characters up to, but not including, the first underscore) when applied to the contig chr1_KI270706v1_random would return chr1 as the first matching group, so would cause quantification data associated with chr1_KI270706v1_random to be attributed to chr1.

autosomes

A list of the autosomes. This is used during methylation quantification to specify the chromosomes that should be used when calculating genome-wide methylation levels. This excludes the allosomes as they would cause a sex-bias in the calculation of genome-wide methylation levels.

mitochondria

The name of the mitochondrial chromosome in the reference genome. This is used during methylation quantification to identify the contig over which the mitochondrial methylation rate will be calculated.

species

Binomial name for the species.

primary_assembly_bed

The path to a primary assembly bed file if relevant. Indicating whether there is a separate subset of contigs that are considered to be the ‘primary assembly’. The pipeline generates a <reference-genome>_primary_assembly.bed for every reference genome.

<<ref_genome>>

Reference Genome Consortium name supplied when launching the reference pipeline

<<species>>

Species supplied when launching the reference pipeline

<<ref_genome_path>>

Automatically applied when launching the reference pipeline. Location of the final reference genome files. This is the shared location expected by the duet pipeline

<<ref_pipeline_version>>

Automatically applied when launching the reference pipeline, additionally stored in the CLI cli_config.yaml file. This is set during the biomodal download make_reference stage

The filename will be in the same data-bucket location as for other CLI results and will have the name of the chosen reference genome. Example is Ptrichocarpa_v4-1.config if you launched the pipeline with the reference genome Ptrichocarpa_v4-1.

Module hardware requirements
Please see the complete overview of module requirements for the reference pipeline.

The module MAKE_BWAMEM2_INDEX may require a large amount of memory but can be run on a single core. Looking at the BWA_MEM2 documentation, the recommendation is to allocate about 28 x the genome size. For example, the human genome is around 3 gigabases, and therefore requires 3 x 28 = ~84GB RAM. Note that this figure needs to include any additional decoy contigs that are part of the reference fasta you are using.

You may have to add a resource section in the nextflow_override.config file in the biomodal script folder to specify the hardware requirements for the MAKE_BWAMEM2_INDEX module in the reference pipeline.

For example:

process {
  withName: 'MAKE_BWAMEM2_INDEX' { cpus = 1
                                    memory = "320GB"}
}
Using new reference genomes in the duet pipeline
To use this new reference genome with the biomodal duet +modC, duet evoC or duet 6-base bioinformatics pipeline, please include the following parameter to the biomodal run duet command:

--reference-genome-name <reference-genome>
--reference-genome-path <reference-genome-file-path>
The --reference-genome-name parameter should be set to the name of the reference genome you have created. The --reference-genome-path parameter should be set to the full local path of the reference genome profile you have created. The default location of this file is in the output directory you specified for the biomodal run make_reference command. If this is in a bucket location, you will need to copy the reference genome profile file to a local or supported file system path before using it with the duet pipeline.

Warning

The new reference genome profile file cannot be located in a cloud bucket, but must be accessible locally or via a supported file system path. I.e. you cannot specify a gs:// or s3:// path as the parameter for --reference-genome-path.

Appendix
Event codes shared with biomodal
Event Codes
Event code

Description

Optional?

100

Downloaded the biomodal CLI package, via the biomodal API

No

101

Completed running the biomodal init command

Yes

102

Completed running the biomodal run duet --test command

Yes

103

Completed running the biomodal run duet command

Yes

105

Completed running the biomodal run make_reference command

Yes

200

Customer preferred to automatically share events and metrics reports. Recorded once during the biomodal init step

Yes

201

Customer preferred to not share events and metrics reports automatically. Recorded once during the biomodal init step

Yes

202

User from the biomodal CRM system has registered for a software download and authentication account, via biomodal API

No

Migrating from biomodal CLI v1 to v2
We recommend that all users install the latest biomodal CLI v2 in a new directory separate from any existing v1 installation. This will ensure your v2 installation is clean and avoids any potential conflicts with existing v1 configuration files. For subsequent v2 upgrades, the migration steps below will not be necessary.

Warning

If you have CLI v1 installed, the v2 installer will automatically add the new installation directory to the beginning of your $PATH, giving it priority over v1.

To migrate from CLI v1 to v2, follow these steps:

Install CLI v2: First, please download and install the latest CLI v2 binary.

Important

After installation, restart your terminal or run source ~/.bashrc (or equivalent for your shell). Verify the correct version is active by running biomodal --version, you should see an output like biomodal CLI version 2.1.1.

Initialize an Instance Directory: Run biomodal init to create a new instance directory with the required configuration files and structure.

Migrate Your Configuration: After you have run biomodal init, please check if you have relevant v1 changes you would like to migrate across to the v2 configuration files: - Copy relevant settings from your v1 config.yaml into the new v2 cli_config.yaml. - Transfer any custom settings from your v1 nextflow.config and error.config into v2 nextflow_override.config. - Adjust paths and parameters as needed to fit the new structure and naming conventions.

Note

The Nextflow configuration syntax remains unchanged, but some CLI configuration parameters have been renamed or reorganised. See the example below for mapping v1 to v2 parameters. This is not a complete list, but highlights the main changes.

# cli_config.yaml (v2 example)
computing_platform:
    cloud_project_id:                 # was 'project_id'
    cloud_region:                     # was 'region'
    demo_data_location:               # replaces 'bucket_url' (now more granular)
    image_registry_location:          # was 'docker_repo_url'
    nextflow_work_directory_location: # was 'work_dir'
    reference_files_location:         # replaces 'bucket_url' (now more granular)
    type:                             # was 'platform'
pipelines:
    duet:
        version:                      # was 'duet_version'
telemetry:
    share_events:                     # replaces 'share_metrics' (now more granular)
    share_metrics:                    # was 'share_metrics'
Some v1 parameters are now deprecated or handled differently:

bucket_url is replaced by more specific parameters like computing_platform.demo_data_location and computing_platform.reference_files_location.

ignore_init_prompts is no longer needed.

init_folder is replaced by the new instance directory structure.

ref_pipeline_version is now mapped internally to pipelines.duet.version.

Other parameters are now hidden and have sensible defaults and generally do not need to be changed:

biomodal_api_baseurl → biomodal.api_url (hidden)

biomodal_reference_bucket → biomodal.reference_files_location (hidden)

biomodal_registry → biomodal.image_registry_location (hidden)

biomodal_releases_bucket → biomodal.pipeline_files_location (hidden)

Commands to read and update the CLI configuration
You can read and update the CLI configuration using the following example commands:

Read the current CLI configuration
biomodal get cli_config --all

Read a specific configuration parameter
biomodal get cli_config computing_platform

Update a specific configuration parameter
biomodal set cli_config telemetry.share_events=false
Support zip file generation via the “get diagnostics” command
You can generate a support zip file containing logs and configuration files using the biomodal get diagnostics command. This command will create a biomodal_logs_<timestamp>.zip file in your current working directory that you can share with biomodal support for troubleshooting purposes.

Example usage where $BIOMODAL_INSTANCE_DIRECTORY is set to /biomodal:

cd $BIOMODAL_INSTANCE_DIRECTORY
biomodal get diagnostics
Diagnostics archive created at: /biomodal/biomodal_logs_2025-11-07_162912.zip
Additional available workflows (advanced users only)
The nf-core community has several publicly available Nextflow pipelines. The nf-core pipelines are designed to be easy to use and are well documented. You can find a list of the nf-core pipelines at https://nf-co.re/pipelines.

nf-core pipelines may have a similar technical setup as your pipeline execution environment, so it is worth checking if there are relevant Nextflow pipeline settings and parameters you can apply to your Nextflow environment.

Release Notes
2.2.0 (2026-11-18)
Adds support for duet 1.7.0

biomodal account self registration support.

2.1.1 (2026-09-04)
Minor bug fixes and documentation updates.

2.1.0 (2026-08-12)
Adds support for pipeline duet 1.6.0 6-base mosaic and duet 1.6.0 +modC mosaic modes (mosaic_6bp, mosaic_5bp).

Adds support for pipeline make_reference v1.1.0.

Various bug fixes and improvements to the CLI, including improved error handling and logging.

2.0.0 (2025-12-01)
We are introducing a completely redesigned Command Line Interface (CLI) with this release. The new v2 CLI has been built from the ground up to offer a more robust, streamlined, and user-friendly experience.

Unlike previous v1 CLI versions, the v2 CLI eliminates the need for complex installation scripts and extensive software dependencies. It’s now delivered as a single binary that runs locally, requiring only Java and a container orchestration tool (Docker, Apptainer, or Singularity) to execute biomodal pipelines on Linux platforms.

The main enhancements over previous versions of the biomodal v1 CLI are:

Minimal software dependencies: The v2 CLI only requires two 3rd party software components: Java and a container runtime (Docker, Apptainer, or Singularity).

Simplified installation: download a single binary - no more script bundles or additional setup tools.

Modern architecture: rewritten using a modern programming language for improved performance and maintainability, replacing legacy Bash scripts.

Intuitive interface: redesigned command structure with built-in help.

Diagnostics packaging: easily generate a ZIP archive of relevant settings and log files using the new biomodal get diagnostics command.

Optimised image downloads: direct download of pre-built module images for Apptainer and Singularity, eliminating the need for local Docker image conversion.

Telemetry Control: you can now opt-in to share Metrics Reports independently of CLI event tracking.

The platforms supported by this release are:

HPC systems

GCP Batch

AWS Batch

Local Linux systems with Docker, Apptainer, or Singularity

The pipelines supported by this release are: - duet +modC evoC multiomics solution v1.5.0 - make_reference v1.0.5

Glossary
Apptainer
An open-source container platform designed for high-performance computing (HPC) environments, enabling users to package entire scientific workflows including software, libraries, and data, into a portable format.

AWS (Amazon Web Services)
A comprehensive cloud computing platform provided by Amazon, offering a wide range of services including computing power, storage, and databases, commonly used for bioinformatics analyses.

BAM file (Binary Alignment Map)
A binary version of a SAM file that stores aligned sequencing reads. Commonly used for efficient storage and analysis of sequence alignment data.

BaseSpace
A cloud-based platform developed by Illumina for storing, analysing, and sharing genomic data generated by Illumina sequencers.

Command Line Interface (CLI)
A text-based interface used to interact with software and operating systems by typing commands.

CPU (Central Processing Unit)
The part of a computer that performs most of the processing. In bioinformatics, CPU power is important for running compute-intensive tasks.

CRAM file
A compressed version of a BAM file that reduces file size by using reference-based compression. Used for efficient storage of sequencing alignment data.

D(h)MR (Differentially [hydroxy]Methylated Region)
Genomic regions that show differences in DNA methylation or hydroxymethylation levels between samples or conditions.

Docker
A platform that uses container technology to package software and its dependencies into isolated environments, enabling reproducible execution across systems.

DISK
Refers to the amount of disk storage space required or allocated for computational tasks, such as storing large sequencing files.

FASTA file
A text-based format for representing nucleotide or protein sequences. Each entry starts with a header line followed by the sequence.

FASTQ file
A text format that stores both biological sequences (usually from next-generation sequencing) and corresponding quality scores.

GCP (Google Cloud Platform)
A suite of cloud computing services by Google, often used for running scalable bioinformatics analyses and managing data.

High-Performance Computing (HPC)
A computing environment that uses clusters of powerful computers to perform large-scale or resource-intensive computations.

JAVA
A widely used programming language and computing platform often required by tools in bioinformatics pipelines, such as GATK.

Linux
An open-source operating system commonly used in bioinformatics and server environments due to its stability and flexibility.

Nextflow
A workflow management system designed for reproducible and scalable data analysis pipelines. Supports execution on local, cluster, and cloud environments.

nf-core pipelines
Community-curated, standardised, and reproducible Nextflow pipelines for a wide range of bioinformatics analyses.

Orchestration VM
A virtual machine responsible for managing or coordinating the execution of workflows and resources, especially in cloud-based analyses.

RAM (Random Access Memory)
A type of computer memory that stores working data and code. Larger RAM allows more data to be processed simultaneously, which is critical for many bioinformatics tasks.

Screen
A terminal multiplexer that allows multiple command-line sessions to be managed within a single terminal window. Useful for long-running processes.

Singularity
The predecessor to Apptainer, Singularity is a container technology optimised for HPC and scientific computing environments.

Terraform
An infrastructure-as-code tool that automates the provisioning and management of cloud infrastructure.

tmux (Terminal Multiplexer)
Like Screen, tmux lets users run multiple terminal sessions in one window, detach and reattach to them, and manage long-running jobs.

TSV file (Tab-Separated Values)
A plain text format for storing data in a tabular form, where each field is separated by a tab character.

VCF file (Variant Call Format)
A standardised text file format for storing gene sequence variations, such as SNPs and indels, detected in sequencing data.

Virtual Machine (VM)
A software-based emulation of a physical computer that runs an operating system and applications in an isolated environment.

Wall-time
The actual elapsed time a task takes to complete from start to finish, as perceived by the user, regardless of CPU time used.

Zarr file
A format for storing large N-dimensional arrays in a compressed, chunked manner. Useful in genomics for storing large datasets like 3D imaging or genomics matrices.