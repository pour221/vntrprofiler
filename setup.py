from setuptools import setup, find_packages

setup(
    name="vntrprofiler",
    version="0.8.9",
    author="",
    description="pipeline for rapid bacterial MLVA",
    packages=find_packages(), 
    install_requires=[
        "pandas>=2.2",
        "numpy>=2.2",
        "RapidFuzz>=3.0",
        'biopython>=1.85',
        'lxml>=6.0',
        'openpyxl>=3.1',
        'beautifulsoup4>=4.13',
        'tqdm>=4.67',
        'tabulate>=0.9'
    ],
    python_requires=">=3.10",
    entry_points={
        "console_scripts": [
            "vntrprofiler = vntrprofiler.cli:main"
        ]
    },
)
