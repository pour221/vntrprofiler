import sys
import subprocess
import shutil
import warnings

class DependenciesSolver:
    """
    Check python package dependencies and external tools. Store needed packages and tools as class attribute.
    """
    exact_packages_versions = {'numpy': 'numpy==2.2.2',
                               'pandas': 'pandas==2.2.3',
                               'tqdm': 'tqdm==4.67.1',
                               'bs4': 'beautifulsoup4==4.13.3',
                               'openpyxl': 'openpyxl==3.1.5',
                               'lxml':'lxml==6.0.0',
                               'RapidFuzz': 'RapidFuzz==3.13.0',
                               'biopython': 'biopython==1.85',
                               'tabulate':'tabulate==0.9.0'}

    py_packages = {'numpy': 'numpy>=2.2',
                   'pandas': 'pandas>=2.2',
                   'tqdm': 'tqdm>=4.67',
                   'beautifulsoup4': 'beautifulsoup4>=4.13',
                   'openpyxl': 'openpyxl>=3.1',
                   'lxml':'lxml>=6.0',
                   'RapidFuzz': 'RapidFuzz>=3.13',
                   'biopython':'biopython>=1.85',
                   'tabulate': 'tabulate>=0.9'
                   }

    cli_tools = {'trf': 'Tandem Repeats Finder v4.09 (https://github.com/Benson-Genomics-Lab/TRF)'}

    def __init__(self):
        self._init_version_getter()

    def _init_version_getter(self):
        """
        Define method to check dependencies
        :return: None
        """
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                import pkg_resources
            self.get_version = lambda name: pkg_resources.get_distribution(name).version
        except ImportError:
            try:
                from importlib.metadata import version as get_version
            except ImportError:
                try:
                    from importlib_metadata import version as get_version
                except ImportError:
                    raise ImportError(
                        f'Unfortunately there are no ways to auto solve dependencies. Please, solve it manually.')
            self.get_version = lambda name: get_version(name)

    def parse_version(self, version_str: str) -> tuple[int] | str:
        """
        Split version into tuple with int
        :param version_str:
        :return:
        """
        try:
            return tuple(map(int, version_str.strip().split(".")))
        except Exception:
            return version_str

    def version_satisfies(self, installed: str, required: str, mode: str):
        """
        Check if package satisfies requirements
        :param installed: str
        :param required: str
        :param mode: str, base or exact
        :return: None
        """
        inst = self.parse_version(installed)
        req = self.parse_version(required)
        return inst == req if mode == "exact" else inst >= req

    def check_python_packages(self, mode="base") -> None:
        """
        Main algorithm to check python packages dependencies
        :param mode: str, base or exact
        :return: None
        """
        assert mode in {"exact", "base"}
        packages = self.exact_packages_versions if mode == "exact" else self.py_packages
        missing_or_wrong = []

        print(f"=======> Check python packages")
        for pkg, spec in packages.items():
            required_version = spec.split("==")[-1] if "==" in spec else spec.split(">=")[-1]
            try:
                installed = self.get_version(pkg)
            except Exception:
                installed = None

            if not installed:
                print(f"=> {pkg} Not installed")
                missing_or_wrong.append(spec)
            elif not self.version_satisfies(installed, required_version, mode):
                print(f"{pkg}={installed}, required {spec}")
                missing_or_wrong.append(spec)
            else:
                print(f"====> {pkg} is OK")

        if missing_or_wrong:
            print(f"\nThe following packages are requried, but not found: {', '.join(missing_or_wrong)}")
            if input("Do you want you install those packages? (y/N) > ").strip().lower() == "y":
                for spec in missing_or_wrong:
                    subprocess.check_call([sys.executable, "-m", "pip", "install", spec])
            else:
                print("Cancel")
                sys.exit(1)

    def check_external_tools(self) -> None:
        """
        Main algorithm to check external tools dependencies
        :return: None
        """
        print("=======> Check external tools")
        for tool in self.__class__.cli_tools:
            if shutil.which(tool):
                print(f"====> {tool} is OK")
            else:
                print(f"=> {tool} not found in PATH. Please add in PATH or install")

    def check_all(self, mode="base") -> None:
        """
        Interface to starting a check
        :param mode: str
        :return: None
        """
        self.check_python_packages(mode=mode)
        self.check_external_tools()

    def get_dependencies(self) -> None:
        """
        Interface to printing list of dependencies
        :return: None
        """
        print('=======> The following python packages are required:')
        print('\n'.join([i for i in self.py_packages.values()]))
        print('=======> The following tools are required:')
        print('\n'.join([i for i in self.cli_tools.values()]))
