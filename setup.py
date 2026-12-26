from pathlib import Path
from setuptools import setup, find_packages

setup(
    name="tetherdockkit",
    version="1.0.0b1",
    description="Automated tethered docking toolkit",
    long_description=Path(__file__).with_name("README.md").read_text(encoding="utf-8"),
    long_description_content_type="text/markdown",
    author="Seung Hwan Hong",
    license="MIT",
    packages=find_packages(),
    scripts=["bin/run_tdock.py", "bin/prepare_core.py", "bin/run_tdock_batch.py"],
    python_requires=">=3.12",
    install_requires=["rdkit", "numpy", "scipy", "PyYAML"],
)
