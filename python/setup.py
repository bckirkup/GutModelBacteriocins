from setuptools import find_packages, setup

setup(
    name="gut-ibm-tools",
    version="0.1.0",
    description="Analysis toolkit for GutIBM Enterobacteriaceae simulation",
    packages=find_packages(),
    python_requires=">=3.11",
    install_requires=[
        "numpy>=1.21",
        "h5py>=3.0",
        "scipy>=1.7",
        "pandas>=1.5",
    ],
    extras_require={
        "viz": ["matplotlib>=3.5"],
        "dev": ["pytest>=7.0", "ruff>=0.1"],
        "aws": ["boto3>=1.28"],
    },
    entry_points={
        "console_scripts": [
            "gut-ibm-batch=gut_ibm_tools.batch_runner:main",
            "gut-ibm-analyze=gut_ibm_tools.checkpoint_analyze:main",
            "gut-ibm-aws-export=gut_ibm_tools.aws_batch_export:main",
            "gut-ibm-aws-status=gut_ibm_tools.aws_batch_status:main",
            "gut-ibm-aws-estimate=gut_ibm_tools.aws_batch_estimate:main",
            "gut-ibm-aws-qa=gut_ibm_tools.aws_batch_qa:main",
            "gut-ibm-aws-branch=gut_ibm_tools.aws_batch_branch:main",
            "gut-ibm-colony=gut_ibm_tools.colony:main",
        ],
    },
)
