# Tips and tricks for developers

This page can be used by developers to better understand certain parts of the code and perform certain actions:

- [Migrate repository from Gitlab to Github](#migrate-repository-from-gitlab-to-github)
- [Run tests](#run-tests)
- [Upload to PyPI](#upload-to-pypi)
- [Check that all reports are created](#check-that-all-reports-are-created)
- [Run Providentia inside Docker container](#run-providentia-inside-docker-container)
- [Create the docs for the first time and upload to readthedocs](#create-the-docs-for-the-first-time-and-upload-to-readthedocs)
- [Generate the docs](#generate-the-docs)
- [Create conda environments](#create-conda-environments)
- [Memory Profiling Code](#memory-profiling-code)
- [Obtain Zenodo Filetrees](#obtain-zenodo-filetrees)

## Migrate repository from Gitlab to Github

Things to do in advance:

- Create a file that maps all users from Gitlab to Github. For example: avilanov in Gitlab is albavilanova in Github. You can use this file as reference https://docs.google.com/spreadsheets/d/1O7pKzNNfRjM8O-iP_fB2HM5AvJiBXq31FO40BLUuu_M/edit?gid=0#gid=0.

- Request permission to Francesco or Albert to become an owner in https://github.com/BSC-ES.

- Invite users who created issues in Gitlab as team members to BSC-ES group in Github.

- Create empty repository in Github.

Once you have completed these steps:

- Prepare to use node-gitlab-2-github repository, which will be used to transfer all issues and milestones:

```bash
git clone --mirror https://earth.bsc.es/gitlab/ac/providentia.git
cd providentia.git
git push --no-verify --mirror git@github.com:BSC-ES/providentia.git
git remote set-url --push origin git@github.com:BSC-ES/providentia.git
git fetch -p origin
git push --no-verify --mirror
```

- Install node-gitlab-2-github: You can try to install the original repository but I don't recommend it since so many things are failing. I fixed them in a forked version at https://github.com/albavilanova/node-gitlab-2-github.

```bash
git clone https://github.com/albavilanova/node-gitlab-2-github
cd node-gitlab-2-github
```

- Edit the settings.ts within the repository that you've just cloned: Leave projectId as 0 the first time you run `npm run start`, that way it will throw an error showing you all the available project ids and their corresponding project names. Then update `settings.ts` with your id and run again. Our `settings.ts` was:

```
import Settings from './src/settings';
export default {
  gitlab: {
    url: 'https://earth.bsc.es/gitlab',
    token: 'YOUR-GITLAB-ACCOUNT-TOKEN',
    projectId: 574,
    listArchivedProjects: true,
    sessionCookie: "***",
  },
  github: {
    owner: 'BSC-ES',
    ownerIsOrg: true,
    token: 'YOUR-GITHUB-ACCOUNT-TOKEN',
    token_owner: 'albavilanova',
    repo: 'providentia',
    recreateRepo: false,
  },
  s3: {
    accessKeyId: null,
    secretAccessKey: null,
    bucket: null,
    region: null,
  },
  usermap: {
    'dbowdalo': 'denebowdalo',
    'avilanov': 'albavilanova',
    'pserrano': 'PaulaSerranoSierra',
    'avilamir': 'albertvilabsc',
    'avradi': 'amaliavr',
    'cmeikle': 'cmeikle',
    'ctena': 'charlio86',
    'cgile': 'carlottagile',
    'cferruz': 'cferruz',
    'eemili': 'emanueleemili',
    'fmacchia': 'f-macchia',
    'fbeninca': 'fbeninca',
    'hpetetin': 'hervepetetin',
    'jescriba': 'jeronimoescribano',
    'jmassagu': 'jomassa',
    'jyun': 'JayoungYun',
    'kdeoliv': 'kdeoliv',
    'kserrade': 'kserradell',
    'lilic': 'atmosphericdust',
    'mguevara': 'mguevarabsc',
    'molid': 'molidg',
    'ojorba': 'orioljorba',
    'pcamps': 'paulacamps',
    'rcruzalv': 'Rafaelaalves15',
    'rgrodofz': 'raphaelgrzg',
    'rgaratac': 'rgaratac1',
    'rsousse': 'rsousse',
    'tvintimi': 'tito-vintimilla',
    'yyousef': 'yarayo',
    'hnavarro': 'hectornav',
  },
  projectmap: {},
  conversion: {
    useLowerCaseLabels: true,
    addIssueInformation: true,
  },
  transfer: {
    description: true,
    milestones: true,
    labels: true,
    issues: true,
    mergeRequests: true,
    releases: true,
  },
  dryRun: false,
  exportUsers: true,
  useIssueImportAPI: true,
  usePlaceholderMilestonesForMissingMilestones: true,
  usePlaceholderIssuesForMissingIssues: true,
  useReplacementIssuesForCreationFails: true,
  useIssuesForAllMergeRequests: false,
  filterByLabel: undefined,
  trimOversizedLabelDescriptions: false,
  skipMergeRequestStates: [],
  skipMatchingComments: [],
  mergeRequests: {
    logFile: './merge-requests.json',
    log: false,
  },
  commitMap: {
  }
} as Settings;
```

Session cookie is obtained from Developer tools -> Application -> Cookies -> _gitlab_session while being in the Gitlab page. Tokens for Gitlab and Github need to be obtained from your account.

- Run code

```bash
npm run start
Transferring Description
Transferring Milestones
Transferring Labels
Transferring Releases
Transferring Issues
...
```

- Once it is finished, go to Github and check if everything is correct. You might see that the commits are not linked to your accounts, that's because they are associated to your BSC emails and not your Gitlab emails. To solve this, create a .mailmap file in your repository. Our .mailmap-gitlab contained:

```
# FORMAT: <replace-with--name>  <replace-with-email>  <commit-name>  <commit-email>
# Omit commit-name or commit-email if same as replace-with.
# git log --pretty="%aN <%aE>%n%cN <%cE>" | sort | uniq

Alba Vilanova               <alba.vilanova@outlook.com>          Alba Vilanova             <alba.vilanova@bsc.es>
Dene Bowdalo                <denebowdalo@googlemail.com>         Dene Bowdalo              <dene.bowdalo@bsc.es>
Paula Serrano Sierra        <paulaserranosierra@gmail.com>       Paula Serrano Sierra      <paula.serrano@bsc.es>
Amalia Vradi                <amalia.vradi@bsc.es>                Amalia Vradi              <amalia.vradi@bsc.es>
Francesco Benincasa         <fbeninca@gmail.com>                 Francesco Benincasa       <francesco.benincasa@bsc.es>
```

Then:

```bash
git clone https://github.com/BSC-ES/providentia.git
cd providentia
git filter-repo --mailmap .mailmap --force
git remote add origin https://github.com/BSC-ES/providentia.git
git push --set-upstream origin master  --force
git push --mirror --force origin
```

It is also possible that the default branch is not set to be the master, you can change that from Settings -> General.

## Run tests

The tests read the data from the folder `tests/data`, which is the path used by the `github` machine. `tests/conftest.py` sets the environment variable `GITHUB_ACTIONS=true` whenever pytest runs, so `get_machine()` returns `github` on any machine. Normal Providentia runs are not affected, since this file is only loaded by pytest.

To run all the pipeline tests in your local machine, run:

```bash
conda activate providentia-env_v[version]
pytest tests
```

If you want to run a specific set of tests (from: test_apply_filter, test_conf, test_filetrees, test_interpolation, test_map_extent, test_plot, test_read_data, test_report, test_save, test_select_stations, test_unit_converter), you can do so by specifying the set:

```bash
pytest tests/test_read_data.py
```

To run a specific test, you will need to edit these files and comment the functions you are not interested in testing.

If you want to recreate the expected data in the tests, set the variable `GENERATE_OUTPUT` in `tests/aux_functions.py` to True temporarily and run the tests once before reverting it back to False.

The expected data is in `tests/reference`, organised first by what is tested and then by network type (`ghost` or `nonghost`):

| Folder | Test | Content |
|---|---|---|
| `conf/` | `test_conf.py` | One file per different result: one or two models, with or without forecast |
| `read/<network type>/` | `test_read_data.py` | The data that is read; `nonghost` also has it with calibration and with forecast |
| `filter/<network type>/` | `test_apply_filter.py` | One file per filter |
| `plot/<network type>/<statistic mode>/<plot type>/` | `test_plot.py` | The data of each plot in CSV files |
| `save/<network type>/<statistic mode>/` | `test_save.py` | The data saved as `.conf`, `.nc` and `.npz` |
| `report/<network type>/` | `test_report.py` | The report in PDF |
| `interpolation/<network type>/` | `test_interpolation.py` | The interpolated files |

The statistic mode is `flattened`, `spatial_temporal` or `temporal_spatial`. To add a test, put its expected data in the folder of what it tests, or in a new folder if nothing similar is tested yet.

The plot, save, report and interpolation tests save what they generate in `tests/artifacts`, with the same structure, so that you can compare it with `tests/reference`. Git ignores this folder. When a test fails on GitHub, you can download it as `tests-artifacts` from the "Artifacts" section of the summary page of the run.

The interpolation tests run `configurations/tests/tests_interpolation_ghost.conf` and `configurations/tests/tests_interpolation_nonghost.conf`, and compare every variable of the interpolated files with `tests/reference/interpolation`. The model files they interpolate are in `tests/data/mod_to_interp`. They keep only every 10th grid point of the original files, because GitHub rejects files over 100 MB. To add a model file, cut it in the same way, using the names of its grid dimensions (e.g. `rlat` and `rlon` in a rotated grid):

```bash
ncks -h -O -4 -L 5 -d lat,,,10 -d lon,,,10 original.nc cut.nc
```

If you use Claude Code, `.claude/settings.json` stops its file-editing tools from changing `tests/data` and `tests/reference`, so any changes to these folders need to be made by you. This does not cover shell commands that Claude Code runs, such as a test run with `GENERATE_OUTPUT` set to True.

If you want to see the coverage report use:

```bash
coverage report -i -m
```

## Upload to PyPI

Every time a version is released, we should update Providentia in PyPI. To do so, we will first create a source distribution in the folder `dist``:

```bash
python setup.py sdist
```

We can check if it can be installed doing:

```bash
pip install dist/providentia-X.X.X.tar.gz
```

If everything is correct, we can proceed to upload our distribution to the website.

To upload the package we need to install twine:

```bash
pip install twine
```

And get an API key in PyPI. I recommend creating a folder in your home directory called .pypirc, with the following content:

```
[pypi]
  username = __token__
  password = pypi-[key]
```

That way you won't be asked for the your credentials anymore. Make sure the version name has been updated in __init__.py, and no more changes are needed since **it is not allowed to update the repository for that version once it is uploaded even if deleted**. Be very sure that everything is working fine at this point, as the uploaded version cannot be overwritten, only deleted.

To upload it, you can do:

```
twine upload dist/providentia-X.X.X.tar.gz
```

## Check that all reports are created

To generate reports for all configuration files under `configurations` folder:

```bash
#!/bin/bash
folder_path="configurations"
error_log="error_log2.txt"
> "$error_log"
for file in "$folder_path"/*; do
        command="./bin/providentia --report --config="$file
  echo
  echo
  echo
  echo "ejecutando: $command"
  output=$(eval $command 2>&1)
  if [ $? -ne 0 ]; then
  	error_type=$(echo "$output" | grep -o -E '[a-zA-Z]*Error')
  	echo "Command failed with exit code $?."
  	echo "File: $file Error: $error_type" >> "$error_log"
  else
    echo "Command executed successfully."
  fi
done
```

## Run Providentia inside Docker container

We need to first build our image:

```bash
docker build -t "providentia-image" .
```

To be able to display the dashboard we will also run these commands:
```bash
export DISPLAY=:1.0
xhost +local:*
```

We can then start the service using compose.yml:
```bash
docker compose run providentia bash
```

This will open a "session" inside our container, from which we can run Providentia.

Prior to that you should update the paths to the volumes (/data, /home/avilanov/software/Providentia) in `compose.yml`, used to access the data and repositories that are found in your local machine (outside the Docker container). The changes you do to your local files will be automatically reflected in the container.

## Create the docs for the first time and upload to readthedocs

Install `myst-parser`, `Sphinx` and `Sphinx-rtd-theme` in your environment and add the modules to your `requirements.txt` file, and to `docs/requirements.txt`, which is what Read the Docs installs (see below).

```bash
conda activate providentia-env_v[version]
pip install myst-parser Sphinx Sphinx-rtd-theme
```

Create a folder called docs inside your repository and do:

```bash
cd docs
sphinx-quickstart
```

This will ask you a few questions (we answered with yes to the question of whether we want to separate source and build folders) and a `conf.py` file, together with other files, will be generated in the `docs/source` folder. You can edit the configuration file. In our case, we added some extensions and plugins:

```
# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = ["myst_parser", "sphinx.ext.todo", "sphinx.ext.viewcode", "sphinx.ext.autodoc", "sphinx_rtd_theme"]
templates_path = ['_templates']
exclude_patterns = []
myst_heading_anchors = 2

# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = 'sphinx_rtd_theme'
html_static_path = ['_static']
html_css_files = [
    'css/custom.css',
]
```

Add your markdown files to `docs/source` and add the .md filenames to `index.rst` in order to show their contents. Then run:

```bash
make clean
make html
```

Here you might get some errors related to the format of your .md files, fix them and run both commands again. This will generate the HTML files under `docs/build`, you can open them from the browser to make sure they look correct.

Now create an account and project in https://app.readthedocs.org/, and associate it with your project in Github, which must be open source. To show the documentation, you will need to create the file .readthedocs.yaml in your repository. Ours looks like this:

```
# Read the Docs configuration file
# See https://docs.readthedocs.io/en/stable/config-file/v2.html for details

# Required
version: 2

# Set the OS, Python version, and other tools you might need
build:
  os: ubuntu-24.04
  tools:
    python: "3.11"

# Build documentation in the "docs/" directory with Sphinx
sphinx:
   configuration: docs/source/conf.py

# Install only what Sphinx needs; Providentia's own packages are mocked in conf.py
python:
  install:
    - requirements: docs/requirements.txt
```

Read the Docs creates a plain Python virtual environment, installs `docs/requirements.txt` in it and runs Sphinx on `docs/source`. It does not create Providentia's whole conda environment: that took so long that builds were cancelled. `docs/requirements.txt` only has Sphinx, its extensions, and matplotlib and numpy, which are needed because `plot_formatting.py` sets the fonts of matplotlib when it is imported. Every other package that Providentia imports is mocked with `autodoc_mock_imports` in `docs/source/conf.py`, so that the [Reference](Reference.rst) page can still import `providentia.library` and show its docstrings.

Trigger a build from your latest commit containing this file and you should be ready to go.

## Generate the docs

Edit the files under `docs/source`, commit them and push. Read the Docs builds the documentation from `docs/source` on every push, so there is nothing else to do: the pages at https://providentia.readthedocs.io/en/latest/ are updated once the build of the `latest` version has passed, which you can follow at https://readthedocs.org/projects/providentia/builds/. Only what reaches `master` is published there.

To see the pages before pushing, build them locally:

```bash
conda activate providentia-env_v4.0.0
cd docs
make clean
make html
```

and open `docs/build/html/index.html` in your browser. `docs/build` is only for this: it is not committed (it is in `.gitignore`) and Read the Docs does not use it. Do not edit anything under `docs/build`, as it gets deleted every time you run `make clean`.

If you add a new package to Providentia and import it at the top of a module used by `providentia.library`, add it to `autodoc_mock_imports` in `docs/source/conf.py`. Otherwise the [Reference](Reference.rst) page comes out empty on Read the Docs, and the build only shows a warning such as `autodoc: failed to import module 'library'`.

## Create conda environments

### Create local environment

`bin/providentia` creates the environment from `environment.yaml` the first time it runs, if `providentia-env_v4.0.0` does not exist. If for some reason you want to create the environment from scratch yourself, you can use:

```
conda env create -f environment.yaml
```

You might get a warning like:

```
WARNING conda.models.version:get_matcher(556): Using .* with relational operator is superfluous and deprecated and will be removed in a future version of conda. Your spec was 1.6.0.*, but conda is ignoring the .* and treating it as 1.6.0
```

This can be removed by updating conda:

```
conda update conda
conda install -n base conda=24.4.0 conda-build=24.3.0
```

Check what the latest versions of [conda](https://github.com/conda/conda/releases) and [conda-build](https://github.com/conda/conda-build/releases) are.

What the first command does is creating an environment called `providentia-env_v4.0.0` with the Python version 3.11.5, and installing `cartopy`, `jupyterlab`, `ghostscript`, `dask`, `nco`, `pyproj`, `proj`, `numpy` and `scipy` with conda, and the Python packages from `requirements.txt` using pip. `environment.yaml` lists the channels `conda-forge` and `nodefaults`, so only `conda-forge` is used, not the channels of your `.condarc` (as `--override-channels` would do). The pip step is run with the environment's own Python (`<environment>/bin/python -m pip`).

`requirements.txt` has the packages of the website (ines-providentia, on BSC's GitLab, public, https://gitlab.earth.bsc.es), which runs in this environment from its checkout; ines-providentia lists no dependencies of its own. The website mode is not available to users yet: `./bin/providentia --website` only says so, and developers run it with `WEBSITE_PATH=<path to ines-providentia> ./bin/providentia --website`, which runs their checkout from its folder, without installing it.

### Create providentia-env_v4.0.0 in MN5

```bash
ENV=/gpfs/projects/bsc32/repository/apps/conda_envs/providentia-env_v4.0.0
PIP_USER=false conda env create -p $ENV -f environment.yaml
```

Run it from the root of Providentia. `PIP_USER=false` keeps pip from installing into your home (`~/.local`), as `--no-user` does. conda runs pip with the environment's Python by its full path. This matters: if a module with its own Python is loaded, such as `anaconda`, its folder can come before the environment's in `PATH` even after `conda activate`, and a plain `pip` then installs into the module and fails with `Permission denied: '/apps/GPP/ANACONDA/...'`. Using `--user` is not the fix. `which python` shows which Python the shell uses.

### Create providentia-env_v4.0.0-nord4 in Nord4

```bash
module unload intel
module load GCC/10.2.0
ENV=/gpfs/projects/bsc32/repository/apps/conda_envs/providentia-env_v4.0.0-nord4
PIP_USER=false conda env create -p $ENV -f environment.yaml
```

Run it from the root of Providentia, as in MN5 above.

## Memory Profiling Code

To memory-profile a function, you can use the `Tracker` method from the `memray` python module.

```python
import memray

def function_to_profile1():
    pass

with memray.Tracker("output_file"):
    function_to_profile1()

```
Use the `memray` command in the terminal to create a human-readable output.

### Setup

- If working **locally**, install Memray with:
```bash
python3 -m pip install memray
```
- If working on **MN5**, load the module with:
```bash
module load memray/1.17.1-foss-2023b-Python-3.11.5
```

### Generate Outputs

To create an interactive flamegraph, use:

```bash
memray flamegraph output_file 
```

To create a text summary, use:

```bash
memray table output_file 
```

To get the detailed stats, use:

```bash
memray stats output_file 
```

## Obtain Zenodo Filetrees

Here the code used to obtain the Zenodo filetrees for the release of the next GHOST versions in Zenodo. 

In order to create individual filetrees, run a modified version of the Providentia Zenodo download. 

First of all, the `download_ghost_network_zenodo` function only has to be runned once with `initial_check = False`. To do so comment these lines on `configuration.py`:

```python
# download GHOST network
#initial_check_nc_files = download_fun(network, initial_check=True)
#files_to_download = self.select_files_to_download(initial_check_nc_files)
#if not initial_check_nc_files or files_to_download:
    download_fun(network, initial_check=False, files_to_download=files_to_download)
```

This makes `download_ghost_network_zenodo` run the next code:

```python
# get the GHOST artifact value for the corresponding network
artifact_network = self.artifact_mapping[network]    

# create temporal dir to store the zip file and its tar components
self.temp_dir = os.path.join(self.download_instance.ghost_root, ".temp", network)
os.makedirs(self.temp_dir, exist_ok=True)

# download zip on the temporal directory
zip_path = self.download_zip(network, artifact_network)

# extract zip on the temporal directory
valid_files_info = self.extract_zip(files_to_download, zip_path, initial_check)

# extract tar on the temporal directory
self.extract_tar(valid_files_info)          
```

Before that modify the `extract_zip` and `extract_tar` functions from the `providentia/download/zenodo.py` module.

```python
def extract_zip(self, network, zip_path):        
  # open the ZIP file
  with ZipFile(zip_path, "r") as zipf:            
      zipf.extractall(self.temp_dir)

      # list all files inside the ZIP
      self.file_paths = [join(self.temp_dir,f) for f in zipf.namelist() if not f.endswith("/")]

def extract_tar(self, network):
  import tarfile
  import json

  json_dict = {}
  for tar_path in tqdm(self.file_paths,desc=f"    Checking {network} tars",):
      with tarfile.open(tar_path, "r:*") as tar:
          _, _, _, _, _, _, _, _, network, resolution, species_tar = tar_path.split('/')
          species = species_tar[:-7]

          if network not in json_dict:
              json_dict[network] = {}
          
          if resolution not in json_dict[network]:
              json_dict[network][resolution] = {}

          if species not in json_dict[network][resolution]:
              json_dict[network][resolution][species] = []

          for member in tar.getmembers():
              file_name = member.name.split('/')[-1]
              if file_name.endswith('.nc'):
                  json_dict[network][resolution][species].append(file_name)

          json_dict[network][resolution][species] = list(sorted(json_dict[network][resolution][species]))
      
  final_path = f"/home/pserrano/providentia/settings/internal/zenodo/zenodo_networks/{self.download_instance.ghost_version}/{network}.json"
  with open(final_path, "w", encoding="utf-8") as f:
      json.dump(json_dict, f, indent=2)

  with open(final_path, "r", encoding="utf-8") as f:
      data = json.load(f)
```

After all the networks have generated individual filetrees, join all of them by running this script:

```python
import os
import json
import yaml
import sys

ghost_version = '1.5.1'

path = f"/home/pserrano/providentia/settings/internal/zenodo/zenodo_networks/{ghost_version}"
ld = os.listdir(path)

yaml_path = f"/home/pserrano/providentia/settings/internal/zenodo/zenodo_{ghost_version}.yaml"
yaml_obj = yaml.safe_load(open(yaml_path))

valid_networks = yaml_obj.keys()
actual_networks = [i[:-5] for i in ld]

if set(valid_networks)-set(actual_networks) or set(actual_networks)-set(valid_networks):
    print(set(valid_networks)-set(actual_networks))
    print()
    print(set(actual_networks)-set(valid_networks))
    sys.exit()

data = {}

for json_file in sorted(ld):
    full_path = os.path.join(path, json_file)
    with open(full_path) as f:
        d = json.load(f)
    n = list(d.keys())[0]
    data[n] = d[n]

final_path = os.path.join(os.path.dirname(os.path.dirname(path)), f'zenodo_ghost_filetree_{ghost_version}.json')
with open(final_path, 'w') as f:
    json.dump(data, f,indent=4)
```

Too see more useful scripts regarding the filetrees [this](https://github.com/BSC-ES/providentia/issues/812) issue.