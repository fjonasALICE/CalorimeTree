import yaml
import subprocess
import os
import re
import shlex
import pathlib
import sys
import argparse
from collections import defaultdict
from difflib import SequenceMatcher
import time
import threading
import importlib
from multiprocessing import Process

try:
    importlib.import_module('rich')
except ImportError:
    activate_script = os.path.join("CaloEnv", "bin", "activate")
    if not os.path.exists(activate_script):
        print(f"Virtual environment activation script not found at {activate_script}")
        sys.exit(1)

    # Use the appropriate shell to activate the virtual environment
    # The current process is replaced by the new shell in a subshell.
    subprocess.run(["bash", "-c", f"source {activate_script} && exec python {' '.join(sys.argv)}"], shell=False)
    sys.exit()  # Exit after running the subprocess to avoid continuing with the current script execution

from rich.progress import Progress, BarColumn, TextColumn, TimeRemainingColumn, TimeElapsedColumn, SpinnerColumn
from rich.console import Console
import logging
from rich.logging import RichHandler
from rich.style import Style
from itertools import cycle
from rich.traceback import install
install()
from rich import print
from rich.panel import Panel

# Define a list of colors to cycle through
COLORS = ["red", "green", "yellow", "blue", "magenta", "cyan", "white"]
settings_colors = []

console = Console()
FORMAT = "%(message)s"
logging.basicConfig(
    level="NOTSET", format=FORMAT, datefmt="[%X]", handlers=[RichHandler()]
)
log = logging.getLogger("rich")

def source_environment(script_path):
    """Source the script and return the updated environment variables."""
    command = f"source {script_path} && env"
    proc = subprocess.Popen(command, shell=True, executable="/bin/bash", stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    out, err = proc.communicate()
    
    if proc.returncode != 0:
        raise RuntimeError(f"Failed to source environment: {err.decode().strip()}")
    
    env = {}
    for line in out.decode().splitlines():
        key, _, value = line.partition("=")
        env[key] = value
    return env

def load_root_environment():
    """Ensure the ROOT environment is loaded."""
    try:
        # Check if ROOT is already loaded
        subprocess.run(['root-config', '--version'], check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        log.info(f"ROOT environment is already loaded.")
    except (subprocess.CalledProcessError, FileNotFoundError):
        # Load ROOT environment
        root_setup_script = "/software/nstrangmann/root/bin/thisroot.sh"  # Update this path
        if os.path.exists(root_setup_script):
            new_env = source_environment(root_setup_script)
            os.environ.update(new_env)
            log.info(f"ROOT environment loaded successfully.")
        else:
            raise FileNotFoundError("ROOT environment setup script not found.")

# Do Event mixing (takes MB and triggered trees, mixes them using  Gale-Shapley stable matching algorithm as root files)
def do_event_mixing():
    print("nothing")

# Read Cuts.yaml file to create folders in IsoGammaJet: In all folders (datasets) create folder for each yaml config
def create_folders():
    print("nothing")

# Function to read YAML files
def read_yaml(file_path):
    with open(file_path, 'r') as file:
        return yaml.safe_load(file)

# def find_files(directory, pattern, output_file):
#     with open(output_file, 'w') as f:
#         for root, dirs, files in os.walk(directory):
#             print(f"Searching in: {root}")  # Debug statement
#             for file in files:
#                 if file.endswith(pattern):
#                     file_path = os.path.join(root, file)
#                     print(f"Found: {file_path}")  # Debug statement
#                     f.write(file_path + '\n')

# if __name__ == "__main__":
#     directory = "/alf/data/nstrangmann/CalorimeTree/Input"  # Replace with the path to your directory
#     pattern = "_101_Charged.root"
#     output_file = "output.txt"  # Output file name
#     find_files(directory, pattern, output_file)


def clear_logs():
    # Delete all existing log files before starting new jobs
    for root, dirs, files in os.walk("./"):
        for file in files:
            if file.endswith("CutsAnalysis.log"):
                os.remove(os.path.join(root, file))

def hadd_root_files(input_folder, output_file, hadd_threads):
    # Collect all ROOT files in the given folder
    root_files = [f for f in os.listdir(input_folder) if (f.startswith('HistosFromTree_') and f.endswith('.root'))]
    if not root_files:
        raise RuntimeError("No ROOT files found in the specified folder.")
    
    # Create the full paths for the ROOT files
    root_files = [os.path.join(input_folder, f) for f in root_files]
    log.info(f"Hadding files: {root_files}")
    command = ['hadd', '-f', '-O', '-j', str(hadd_threads), output_file] + root_files

    # Run without pipe capture so hadd can stream output freely and use selected cores
    result = subprocess.run(command)

    if result.returncode != 0:
        raise RuntimeError("hadd failed")
    else:
        print(f"Successfully combined ROOT files into {output_file}")

        # Delete the original ROOT files
        for root_file in root_files:
            try:
                os.remove(root_file)
                # log.info(f"Want to delete file: {root_file}")
            except OSError as e:
                log.error(f"Error deleting file {root_file}: {e}")

def run_macro(dataset, setting, cut, nSplit, runOptions):
    """Submit SLURM makeHistosFromTree jobs and wait for them to complete.

    All post-processing (hadd, purity, plotting) is intentionally NOT done
    here.  This function runs inside a multiprocessing.Process (fork), and
    the rich Progress object lives only in the parent.  Calling
    progress.update() from a forked child deadlocks because the parent's
    rendering thread (which holds internal locks) is not copied by fork.
    Post-processing is therefore performed in the parent after all child
    processes have joined.
    """
    processes = []

    doMakeHistos = runOptions['doMakeHistos']
    configPath = runOptions.get('configPath', 'RunConfig.yaml')
    nodelist = runOptions.get('nodelist', None)
    nodelist_opt = f'--nodelist={nodelist} ' if nodelist else ''

    for iJob in range(1, nSplit + 1):
        if doMakeHistos:
            command = f'srun --partition=short {nodelist_opt}--job-name=ct_{iJob} --output={dataset}/{setting}/{cut}/log_{iJob}_CutsAnalysis.log root -b -q ./Analysis/makeHistosFromTree\_C.so\(\\"{dataset}/{setting}/{cut}\\"\,\{iJob}\,\\"{configPath}\\"\)'
        else:
            command = f'echo "Skipping makeHistosFromTree (doMakeHistos=false)" >> {dataset}/{setting}/{cut}/log_{iJob}_CutsAnalysis.log'
        process = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        processes.append((iJob, process))
        if doMakeHistos:
            time.sleep(0.2)

    for _, process in processes:
        process.wait()

def run_multiple_macros(jobs , runOptions):
    color_cycle = cycle(COLORS)  # Create a cycle iterator for colors
    trainconfig_colors = {}
    console = Console()

    doMakeHistos = runOptions['doMakeHistos']
    doPlotting = runOptions['doPlotting']
    doAnalysisExclGammaJet = runOptions['doAnalysisExclGammaJet']
    doPlottingExclGammaJet = runOptions['doPlottingExclGammaJet']
    doPurity = runOptions['doPurity']
    doPlottingPurity = runOptions['doPlottingPurity']
    haddThreads = runOptions.get('haddThreads', max(1, os.cpu_count() or 1))
    configPath = runOptions.get('configPath', 'RunConfig.yaml')
    nodelist = runOptions.get('nodelist', None)
    nodelist_opt = f'--nodelist={nodelist} ' if nodelist else ''

    # Initialize a single Progress object
    with Progress(
        SpinnerColumn(),
        TextColumn("[progress.description]{task.description}"),
        BarColumn(),
        TimeRemainingColumn(),
        console=console
    ) as progress:
        tasks = {}
        processes = []
        job_info = []  # parallel list: (dataset, trainconfig, cut, nSplit, task_id)

        for job in jobs:
            dataset, trainconfig, cut, nSplit = job[:4]  # Ensure we only unpack the expected number of elements
            nSplit = int(nSplit)  # Ensure nSplit is an integer
            description = f"{dataset}, {trainconfig}, {cut}"

            # Assign a new color if not already assigned
            if trainconfig not in trainconfig_colors:
                color = next(color_cycle)
                style = f"[{color}]"
                trainconfig_colors.update({trainconfig : style})

            # Create a new task with a styled description
            task_id = progress.add_task(f"{trainconfig_colors[trainconfig]}{description}[/]", total=100)
            tasks[description] = task_id

            # run_macro only submits SLURM jobs and waits — no progress object
            # passed to avoid fork-safety deadlocks with rich's rendering thread.
            process = Process(target=run_macro, args=(dataset, trainconfig, cut, nSplit, runOptions))
            processes.append(process)
            job_info.append((dataset, trainconfig, cut, nSplit, task_id))
            process.start()

        # Monitor progress from log files in the parent process (no fork-safety issues)
        def monitor_all_progress():
            while any(p.is_alive() for p in processes):
                for dataset, trainconfig, cut, nSplit, task_id in job_info:
                    progress_values = []
                    for iJob in range(1, nSplit + 1):
                        log_file = f"{dataset}/{trainconfig}/{cut}/log_{iJob}_CutsAnalysis.log"
                        if os.path.exists(log_file):
                            try:
                                with open(log_file, 'r') as f:
                                    lines = f.readlines()
                                for line in reversed(lines):
                                    match = re.search(r'\[(\d+(\.\d+)?)%\]', line)
                                    if match:
                                        progress_values.append(float(match.group(1)))
                                        break
                            except OSError:
                                pass
                    if progress_values:
                        progress.update(task_id, completed=min(progress_values))
                time.sleep(0.5)

        monitor_thread = threading.Thread(target=monitor_all_progress, daemon=True)
        monitor_thread.start()

        for process in processes:
            process.join()

        monitor_thread.join(timeout=2)

        # Mark all as complete
        for task_id in tasks.values():
            progress.update(task_id, completed=100)

    # ----------------------------------------------------------------
    # Post-processing: hadd → purity → plotting
    # Runs in the parent process after all SLURM jobs have finished.
    # This avoids the fork-safety issue and makes exceptions visible.
    # ----------------------------------------------------------------
    for dataset, trainconfig, cut, nSplit, _ in job_info:
        if doMakeHistos:
            hadd_root_files(
                f'{dataset}/{trainconfig}/{cut}',
                f'{dataset}/{trainconfig}/{cut}/HistosFromTree.root',
                haddThreads
            )
        if doPurity:
            command = f'srun --partition=short {nodelist_opt}--job-name=ctp --output={dataset}/{trainconfig}/{cut}/log_Purity_CutsAnalysis.log root -b -q ./Analysis/calculatePurity\_C.so\(\\"{dataset}/{trainconfig}/{cut}\\"\,0\,\\"{configPath}\\"\)'
            result = subprocess.run(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            if result.returncode != 0:
                log.error(result.stderr)
                raise RuntimeError("calculatePurity.C failed")
        if doPlotting:
            command = f'srun --partition=short {nodelist_opt}--job-name=ctp --output={dataset}/{trainconfig}/{cut}/log_plot_CutsAnalysis.log root -b -q ./Analysis/plotHistosFromTree\_C.so\(\\"{dataset}/{trainconfig}/{cut}\\"\,0\,\\"{configPath}\\"\)'
            result = subprocess.run(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            if result.returncode != 0:
                log.error(result.stderr)
                raise RuntimeError("plotHistosFromTree.C failed")
        if doAnalysisExclGammaJet:
            command = f'srun --partition=short {nodelist_opt}--job-name=ctp --output={dataset}/{trainconfig}/{cut}/log_AnalysisExclGammaJet.log root -b -q ./Analysis/analyseExclGammaJet\_C.so\(\\"{dataset}/{trainconfig}/{cut}\\"\,0\,\\"{configPath}\\"\)'
            result = subprocess.run(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            if result.returncode != 0:
                log.error(result.stderr)
                raise RuntimeError("analyseExclGammaJet.C failed")
        if doPlottingExclGammaJet:
            command = f'srun --partition=short {nodelist_opt}--job-name=ctp --output={dataset}/{trainconfig}/{cut}/log_PlottingExclGammaJet.log root -b -q ./Analysis/plotExclGammaJet\_C.so\(\\"{dataset}/{trainconfig}/{cut}\\"\,0\,\\"{configPath}\\"\)'
            result = subprocess.run(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            if result.returncode != 0:
                log.error(result.stderr)
                raise RuntimeError("plotExclGammaJet.C failed")
        if doPlottingPurity:
            command = f'srun --partition=short {nodelist_opt}--job-name=ctp --output={dataset}/{trainconfig}/{cut}/log_PlottingPurity.log root -b -q ./Analysis/plotPurity\_C.so\(\\"{dataset}/{trainconfig}/{cut}\\"\,0\,\\"{configPath}\\"\)'
            result = subprocess.run(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            if result.returncode != 0:
                log.error(result.stderr)
                raise RuntimeError("plotPurity.C failed")


def check_files_need_distributing(subdirectory, nSplit):
    max_i = -1
    pattern = re.compile(r'_group_(\d+)')

    # Iterate through the files in the given subdirectory
    for filename in os.listdir(subdirectory):
        match = pattern.search(filename)
        if match:
            i = int(match.group(1))
            if i > max_i:
                max_i = i

    return max_i != nSplit

def delete_existing_grouped_files(subdirectory):
    pattern = "_group_"

    # Iterate through the files in the given subdirectory
    for filename in os.listdir(subdirectory):
        if pattern in filename:
            file_path = os.path.join(subdirectory, filename)
            if os.path.isfile(file_path):
                os.remove(file_path)
                log.info(f"Deleted file: {file_path}")

def get_file_size(file_path):
    if os.path.isfile(file_path):
        return os.path.getsize(file_path)
    else:
        return 0

def distribute_files_evenly(file_groups, num_output_files):
    # Sort groups by the size of the main files (excluding _histos_)
    file_groups.sort(key=lambda x: get_file_size(x[0]), reverse=True)
    
    output_files = [[] for _ in range(min(num_output_files, len(file_groups)))]
    output_sizes = [0] * len(output_files)
    
    for main_file, histos_file in file_groups:
        smallest_file_idx = output_sizes.index(min(output_sizes))
        output_files[smallest_file_idx].append(main_file)
        if histos_file:
            output_files[smallest_file_idx].append(histos_file)
        output_sizes[smallest_file_idx] += get_file_size(main_file)
    
    return output_files

def distribute_files(analysisdirectory, inputdatapath, trainconfig, num_output_files):
    analysisdirectory+='/InputFiles'
    if check_files_need_distributing(analysisdirectory, num_output_files):
        log.info(f"Distributing files for {analysisdirectory}...")
        delete_existing_grouped_files(analysisdirectory)
    else:
        log.info(f"Files in {analysisdirectory} do not need to be redistributed")
        grouped_files = [
            f for f in os.listdir(analysisdirectory)
            if re.fullmatch(r'InputFiles_group_\d+\.txt', f)
        ]
        return len(grouped_files)

    input_file=inputdatapath + '/InputFiles_GammaIsoTree_' + trainconfig + '.txt'

    input_path = pathlib.Path(input_file).resolve()
    input_directory = input_path.parent
    
    try:
        with open(input_path, 'r') as f:
            file_paths = [line.strip() for line in f.readlines()]
    except FileNotFoundError:
        log.fatal(f"The file {input_file} does not exist.")
    
    # Group files by their main part (excluding _histos_)
    file_dict = defaultdict(lambda: [None, None])
    for path in file_paths:
        if "_histos_" in path:
            main_path = path.replace("_histos_", "_")
            file_dict[main_path][1] = path
        else:
            file_dict[path][0] = path
    
    # Create list of pairs (main file, histos file or None)
    file_groups = [(main_file, histos_file) for main_file, histos_file in file_dict.values() if main_file]
    if len(file_groups) == 0:
        log.warning(f"No input file groups found in {input_file}.")
        return 0
    
    if len(file_groups) < num_output_files:
        log.warning(f"Warning: Number of input file groups ({len(file_groups)}) is less than the number of requested output files ({num_output_files}). Creating {len(file_groups)} output files instead.")
        num_output_files = len(file_groups)
    
    distributed_files = distribute_files_evenly(file_groups, num_output_files)
    
    for i, file_group in enumerate(distributed_files):
        output_file_name = f"InputFiles_group_{i+1}{input_path.suffix}"
        output_file_path = f"{analysisdirectory}/{output_file_name}"
        with open(output_file_path, 'w') as f:
            for path in file_group:
                f.write(f"{path}\n")
    
    log.info(f"Distributed paths into {num_output_files} files in the directory: {analysisdirectory}")
    return num_output_files

def _yaml_cpp_aclic_include_setup():
    """Prefer Ubuntu yaml-cpp 0.8 when /usr/local still has a 0.6 copy.

    gcc ignores -I/usr/include because it is already a system directory, so
    /usr/local/include wins. A non-system -I wrap directory avoids that.
    """
    sys_yaml = "/usr/include/yaml-cpp"
    local_yaml = "/usr/local/include/yaml-cpp"
    if not (os.path.isdir(sys_yaml) and os.path.isdir(local_yaml)):
        return ""
    wrap_dir = "/tmp/calorimetree-yaml-cpp-wrap"
    os.makedirs(wrap_dir, exist_ok=True)
    link = os.path.join(wrap_dir, "yaml-cpp")
    if os.path.islink(link) or os.path.exists(link):
        os.remove(link)
    os.symlink(sys_yaml, link)
    return f'gSystem->AddIncludePath("-I{wrap_dir}"); '

def compile_root_macro(macro_path):
    """ACLiC-compile a ROOT macro, linking the system yaml-cpp library.

    ACLiC does not infer -lyaml-cpp from the headers. CompileMacro loads the
    library without running the dummy entry point.
    """
    so_path = macro_path.replace(".C", "_C.so")
    yaml_sym_0_6 = "_ZN4YAML6detail9node_data14convert_to_mapESt10shared_ptrINS0_13memory_holderEE"
    need_yaml_0_8 = os.path.isdir("/usr/include/yaml-cpp") and os.path.isdir("/usr/local/include/yaml-cpp")
    if os.path.isfile(so_path):
        ldd = subprocess.run(["ldd", so_path], capture_output=True, text=True)
        nm = subprocess.run(["nm", so_path], capture_output=True, text=True)
        if "libyaml-cpp" not in ldd.stdout or (need_yaml_0_8 and yaml_sym_0_6 in nm.stdout):
            os.remove(so_path)

    command = (
        "root -q -b -x -e '"
        f"{_yaml_cpp_aclic_include_setup()}"
        'gSystem->AddLinkedLibs(" -lyaml-cpp"); '
        f'if (!gSystem->CompileMacro("{macro_path}", "k")) gSystem->Exit(1);'
        "'"
    )
    result = subprocess.run(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if result.returncode != 0:
        log.error(f"Error compiling {macro_path}:")
        log.error("Error message reads:")
        log.exception(result.stderr)
        raise RuntimeError("Compilation failed")
    if os.path.isfile(so_path):
        ldd = subprocess.run(["ldd", so_path], capture_output=True, text=True)
        nm = subprocess.run(["nm", so_path], capture_output=True, text=True)
        if "libyaml-cpp" not in ldd.stdout or (need_yaml_0_8 and yaml_sym_0_6 in nm.stdout):
            log.error(f"{so_path} does not link the system yaml-cpp 0.8 ABI")
            log.error(ldd.stdout)
            raise RuntimeError("Compilation failed")

def compile_makeHistosFromTree():
    compile_root_macro("./Analysis/makeHistosFromTree.C")
def compile_plotHistosFromTree():
    compile_root_macro("./Analysis/plotHistosFromTree.C")
def compile_analyseExclGammaJet():
    compile_root_macro("./Analysis/analyseExclGammaJet.C")
def compile_plotExclGammaJet():
    compile_root_macro("./Analysis/plotExclGammaJet.C")
def compile_calculatePurity():
    compile_root_macro("./Analysis/calculatePurity.C")
def compile_plotPurity():
    compile_root_macro("./Analysis/plotPurity.C")

def check_and_create_folder(folder_path):
    # Check if the folder exists
    if not os.path.exists(folder_path):
        # If the folder does not exist, create it
        os.makedirs(folder_path)
        log.info(f"Folder '{folder_path}' created.")
    else:
        log.info(f"Folder '{folder_path}' already exists.")

def run_debug(doPlotting, doAnalysisExclGammaJet, doPlottingExclGammaJet, doPurity=False, doPlottingPurity=False, configPath='RunConfig.yaml'):
    # makeHistosFromTree(AnalysisDirectory, jobId=0, configPath)
    process = subprocess.run(f'root -b -q -x ./Analysis/makeHistosFromTree.C\\(\\"DummyDataSet/DummyTrainConfig/Standard\\"\\,\\0\\,\\"{configPath}\\"\\)', shell=True)
    process = subprocess.run('mv DummyDataSet/DummyTrainConfig/Standard/HistosFromTree_0.root DummyDataSet/DummyTrainConfig/Standard/HistosFromTree.root', shell=True)
    # plotHistosFromTree / analyseExclGammaJet / plotExclGammaJet: (AnalysisDirectory, isDebugRun, configPath); use 0 for isDebugRun (debug run)
    if doPlotting:
        process = subprocess.run(f'root -b -q -l ./Analysis/plotHistosFromTree.C\\(\\"DummyDataSet/DummyTrainConfig/Standard\\"\\,0\\,\\"{configPath}\\"\\)', shell=True, check=True)
    if doAnalysisExclGammaJet:
        process = subprocess.run(f'root -b -q -l ./Analysis/analyseExclGammaJet.C\\(\\"DummyDataSet/DummyTrainConfig/Standard\\"\\,0\\,\\"{configPath}\\"\\)', shell=True, check=True)
    if doPlottingExclGammaJet:
        process = subprocess.run(f'root -b -q -l ./Analysis/plotExclGammaJet.C\\(\\"DummyDataSet/DummyTrainConfig/Standard\\"\\,0\\,\\"{configPath}\\"\\)', shell=True, check=True)
    if doPurity:
        process = subprocess.run(f'root -b -q -l ./Analysis/calculatePurity.C\\(\\"DummyDataSet/DummyTrainConfig/Standard\\"\\,0\\,\\"{configPath}\\"\\)', shell=True, check=True)
    if doPlottingPurity:
        process = subprocess.run(f'root -b -q -l ./Analysis/plotPurity.C\\(\\"DummyDataSet/DummyTrainConfig/Standard\\"\\,0\\,\\"{configPath}\\"\\)', shell=True, check=True)

def run_combineExclGammaJet(analysis_directory, config_yaml):
    process = subprocess.run(f'root -x -q -b ./Analysis/combineExclGammaJet.C\(\\"{analysis_directory}\\"\,\\"{config_yaml}\\"\)', shell=True, check=True)

def _parse_cut_list(cut_spec, cuts_config):
    if cut_spec == 'disabled':
        return set()
    if cut_spec == 'full':
        return set(cuts_config.keys())
    return {cut.strip() for cut in str(cut_spec).split(',') if cut.strip()}

def _dataset_has_trainconfig_and_cut(analysis_config, cuts_config, dataset_name, trainconfig, cut_name):
    dataset_config = analysis_config.get(dataset_name)
    if not isinstance(dataset_config, dict) or 'trainconfigs' not in dataset_config:
        raise RuntimeError(f'Dataset "{dataset_name}" is not defined in the run config.')
    if trainconfig not in dataset_config['trainconfigs']:
        raise RuntimeError(f'Trainconfig "{trainconfig}" is not defined for dataset "{dataset_name}".')
    available_cuts = _parse_cut_list(dataset_config['trainconfigs'][trainconfig], cuts_config)
    if not available_cuts:
        raise RuntimeError(f'Dataset "{dataset_name}" trainconfig "{trainconfig}" is disabled in the run config.')
    if cut_name not in available_cuts:
        raise RuntimeError(
            f'Cut "{cut_name}" is not enabled for dataset "{dataset_name}" trainconfig "{trainconfig}". '
            f'Enabled cuts: {sorted(available_cuts)}'
        )

def _histos_from_tree_path(dataset_name, trainconfig, cut_name):
    return f"{dataset_name}/{trainconfig}/{cut_name}/HistosFromTree.root"

def run_correct_results(analysis_config, cuts_config, do_correct_results, nodelist=None):
    if not do_correct_results:
        return
    correct_results_cfg = analysis_config.get('correctResults', None)
    if not correct_results_cfg:
        log.warning("doCorrectResults=true but no correctResults section found. Skipping correction jobs.")
        return

    jobs = correct_results_cfg.get('jobs', []) if isinstance(correct_results_cfg, dict) else []
    if not isinstance(jobs, list):
        raise RuntimeError('correctResults.jobs must be a list of job definitions.')
    if len(jobs) == 0:
        log.warning("correctResults.jobs is empty. Nothing to run.")
        return

    nodelist_opt = f'--nodelist={nodelist} ' if nodelist else ''
    for idx, job in enumerate(jobs):
        if not isinstance(job, dict):
            raise RuntimeError(f"correctResults.jobs[{idx}] must be a dictionary.")

        name = job.get('name', f'correctResultsJob{idx + 1}')
        data_dataset = job.get('dataDataset', None)
        mc_dataset = job.get('mcDataset', None)
        trainconfig = job.get('trainconfig', 'Run3')
        shared_cut = job.get('cut', 'Standard')
        data_cut = job.get('dataCut', shared_cut)
        mc_cut = job.get('mcCut', shared_cut)
        output_dir = job.get('outputFolder', f'correctResults/{name}')
        qa_dir = job.get('qaDir', 'ClusterQA')
        m02_hist_name = job.get('m02HistName', 'hIsoGammaM02pT')

        if not data_dataset or not mc_dataset:
            raise RuntimeError(
                f'correctResults job "{name}" requires dataDataset and mcDataset.'
            )

        _dataset_has_trainconfig_and_cut(analysis_config, cuts_config, data_dataset, trainconfig, data_cut)
        _dataset_has_trainconfig_and_cut(analysis_config, cuts_config, mc_dataset, trainconfig, mc_cut)

        data_histos_path = _histos_from_tree_path(data_dataset, trainconfig, data_cut)
        mc_histos_path = _histos_from_tree_path(mc_dataset, trainconfig, mc_cut)
        for hist_path in [data_histos_path, mc_histos_path]:
            if not os.path.isfile(hist_path):
                raise RuntimeError(
                    f'correctResults job "{name}" cannot find required file "{hist_path}". '
                    f'Run the histogram production step first.'
                )

        os.makedirs(output_dir, exist_ok=True)
        macro_expr = (
            f'./Analysis/correctResults.C("{data_histos_path}","{mc_histos_path}",'
            f'"{output_dir}","{qa_dir}","{m02_hist_name}")'
        )
        command = f"root -b -q '{macro_expr}'"
        if nodelist:
            command = (
                f'srun --partition=short {nodelist_opt}--job-name=ct_correct_{idx + 1} '
                f'--output={shlex.quote(output_dir)}/log_correctResults_CutsAnalysis.log {command}'
            )

        log.info(f'Running correctResults job "{name}" for {data_dataset} ({data_cut}) vs {mc_dataset} ({mc_cut}) ({trainconfig})')
        result = subprocess.run(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if result.returncode != 0:
            log.error(result.stdout)
            log.error(result.stderr)
            raise RuntimeError(f'correctResults job "{name}" failed')
        log.info(f'Finished correctResults job "{name}". QA plots written to {output_dir}')

# Function to parse command line arguments
def parse_args():
    parser = argparse.ArgumentParser(description='Script for processing datasets.')
    parser.add_argument('--debug', action='store_true', help='Enable debug mode')
    parser.add_argument('--config', type=str, help='Path to the configuration file, defaults to RunConfig.yaml', default='RunConfig.yaml')
    parser.add_argument('--nodelist', type=str, help='SLURM nodelist to run jobs on (e.g., node01 or node[01-03])', default=None)
    return parser.parse_args()

# Main function
def main():

    args = parse_args()
    doDebug = args.debug

    # Ensure ROOT environment is loaded
    load_root_environment()

    analysis_config = read_yaml(args.config)

    doPlotting = analysis_config.get('doPlotting')
    doIsoGamma = analysis_config.get('doIsoGamma')
    doJets = analysis_config.get('doJets')
    doGGPi0 = analysis_config.get('doGGPi0')
    domPi0 = analysis_config.get('domPi0')
    doSubstructure = analysis_config.get('doSubstructure')
    doAnalysisExclGammaJet = analysis_config.get('doAnalysisExclGammaJet')
    doPlottingExclGammaJet = analysis_config.get('doPlottingExclGammaJet')
    doCombineExclGammaJet = analysis_config.get('doCombineExclGammaJet')
    doCorrectResults = analysis_config.get('doCorrectResults', False)
    doPurity = analysis_config.get('doPurity', False)
    doPlottingPurity = analysis_config.get('doPlottingPurity', False)
    default_hadd_threads = max(1, os.cpu_count() or 1)
    hadd_threads = analysis_config.get('haddThreads', default_hadd_threads)
    try:
        hadd_threads = int(hadd_threads)
    except (TypeError, ValueError):
        log.warning(f"Invalid haddThreads value ({hadd_threads}), using default {default_hadd_threads}")
        hadd_threads = default_hadd_threads
    if hadd_threads < 1:
        log.warning(f"Invalid haddThreads value ({hadd_threads}), using default {default_hadd_threads}")
        hadd_threads = default_hadd_threads
    log.info(f"Using {hadd_threads} threads for hadd merging.")
    # doMakeHistos controls makeHistosFromTree independently of the content flags.
    # Defaults to true when any content flag is set, but can be set to false explicitly
    # to skip tree-making and run only downstream steps (e.g. purity, plotting) on
    # an already-existing HistosFromTree.root.
    doMakeHistos = analysis_config.get('doMakeHistos',
                       bool(doIsoGamma or doJets or doGGPi0 or domPi0 or doSubstructure))
    log.info("Starting the analysis...")
    log.info("Detected options:")
    log.info(f"doMakeHistos: {doMakeHistos} | doIsoGamma: {doIsoGamma} | doJets: {doJets} | doGGPi0: {doGGPi0} | domPi0: {domPi0} | doSubstructure: {doSubstructure} | doPlotting: {doPlotting} | doAnalysisExclGammaJet: {doAnalysisExclGammaJet} | doPlottingExclGammaJet: {doPlottingExclGammaJet} | doCombineExclGammaJet: {doCombineExclGammaJet} | doCorrectResults: {doCorrectResults} | doPurity: {doPurity} | doPlottingPurity: {doPlottingPurity}")
    if args.nodelist:
        log.info(f"SLURM nodelist: {args.nodelist}")

    
    
    if doDebug:
        run_debug(doPlotting, doAnalysisExclGammaJet, doPlottingExclGammaJet, doPurity, doPlottingPurity, args.config)
        exit()

    cuts_config = read_yaml('Cuts.yaml')
    
    # only compile what is needed for the selected options
    if doMakeHistos:
        log.info("Compiling makeHistosFromTree.C...")
        compile_makeHistosFromTree()
    if doPlotting:
        log.info("Compiling plotHistosFromTree.C...")
        compile_plotHistosFromTree()
    if doAnalysisExclGammaJet:
        log.info("Compiling analyseExclGammaJet.C...")
        compile_analyseExclGammaJet()
    if doPlottingExclGammaJet:
        log.info("Compiling plotExclGammaJet.C...")
        compile_plotExclGammaJet()
    if doPurity:
        log.info("Compiling calculatePurity.C...")
        compile_calculatePurity()
    if doPlottingPurity:
        log.info("Compiling plotPurity.C...")
        compile_plotPurity()

    requested_nsplit = analysis_config.get('nParallelJobsPerVar', 1)
    log.info(f"Requested up to {requested_nsplit} parallel jobs per variation.")

     # Clear all existing log files
    clear_logs()

    # Keep track of processed MC productions to ensure distribute_files runs only once per MC production
    processed_settings = set()
    split_per_setting = {}
    jobs = []

    dataset_configs = {
        dataset_name: dataset_cfg
        for dataset_name, dataset_cfg in analysis_config.items()
        if isinstance(dataset_cfg, dict) and 'trainconfigs' in dataset_cfg
    }
    for dataset, settings in dataset_configs.items():
        # Now we know this is actually a dataset
        inputdatapath = settings.get('path', None)
        for trainconfig, cut in settings['trainconfigs'].items():
            trainconfigdir = f'{dataset}/{trainconfig}'
            if (dataset, trainconfig) not in processed_settings and cut != 'disabled':
                if not inputdatapath:
                    log.warning(f"No path specified for dataset {dataset}. Skipping.")
                    continue
                check_and_create_folder(f'{trainconfigdir}/InputFiles')
                effective_nsplit = distribute_files(trainconfigdir, inputdatapath, trainconfig, requested_nsplit)
                if effective_nsplit < 1:
                    log.warning(f"No input files found for {dataset}/{trainconfig}. Skipping all cuts for this trainconfig.")
                    continue
                split_per_setting[(dataset, trainconfig)] = effective_nsplit
                processed_settings.add((dataset, trainconfig))
            effective_nsplit = split_per_setting.get((dataset, trainconfig))
            if not effective_nsplit:
                continue
            
            if cut == 'disabled':
                continue
            # elif cut == 'Standard':
            #     check_and_create_folder(f'{trainconfigdir}/{cut}')
            #     jobs.append((dataset, trainconfig, cut, nSplit))
            elif cut == 'full':
                for cut_name in cuts_config.keys():
                    check_and_create_folder(f'{trainconfigdir}/{cut_name}')
                    jobs.append((dataset, trainconfig, cut_name, effective_nsplit))
            else:
                # split string comma separated to extract multiple cuts
                try:
                    cuts = cut.split(',')
                # if it does not work for any reason, just continue
                except:
                    log.warning(f"Could not split cuts for {dataset}/{trainconfig}. Skipping.")
                    continue
                for cut_name in cuts:
                    # remove all white spaces from cut_name
                    cut_name = cut_name.replace(" ", "")
                    # check if cut name is in cuts_config.keys(). If it is not, if one found an entry that is onlye different by one character ask "Did you mean ..."
                    foundCut = False
                    similarCut = ""
                    simScore = 0
                    for cut_name_config in cuts_config.keys():
                        if cut_name_config.lower() == cut_name.lower():
                            cut_name = cut_name_config
                            foundCut = True
                            break
                        # if you found a match that is similar (only one character different) ask if the user meant that
                        else:
                            s = SequenceMatcher(None, cut_name_config.lower(), cut_name.lower()).ratio()
                            if s > simScore:
                                similarCut = cut_name_config
                                simScore = s
                    if not foundCut:
                        log.error(f'Cut "{cut_name}" not found in Cuts.yaml. Skipping.')
                        if similarCut:
                            log.error(f'Did you maybe mean "{similarCut}" (y or n)?')
                            # wait for user interaction
                            usrInp = input("(y or n)")
                            if usrInp == "y":
                                cut_name = similarCut
                                foundCut = True
                            else:
                                continue  
                    if foundCut:
                        check_and_create_folder(f'{trainconfigdir}/{cut_name}')
                        jobs.append((dataset, trainconfig, cut_name, effective_nsplit))
    runOptions = { 'doMakeHistos': doMakeHistos, 'doIsoGamma': doIsoGamma, 'doJets': doJets, 'doGGPi0': doGGPi0, 'domPi0': domPi0, 'doSubstructure': doSubstructure, 'doPlotting': doPlotting, 'doAnalysisExclGammaJet': doAnalysisExclGammaJet, 'doPlottingExclGammaJet': doPlottingExclGammaJet, 'doPurity': doPurity, 'doPlottingPurity': doPlottingPurity, 'haddThreads': hadd_threads, 'nodelist': args.nodelist, 'configPath': args.config }
    run_multiple_macros(jobs,runOptions)
    run_correct_results(analysis_config, cuts_config, doCorrectResults, args.nodelist)

    # combine excl gamma jet
    if doCombineExclGammaJet:
        curDir = os.getcwd()
        run_combineExclGammaJet(curDir, args.config)


if __name__ == "__main__":
    main()
