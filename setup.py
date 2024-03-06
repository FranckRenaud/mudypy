import setuptools


with open("README.md", "r") as fh:
    long_description = fh.read()

setuptools.setup(
    name="multicorps",
    version='1.0',
    author="F. Renaud",
    author_email="franck.renaud@isae-supmeca.fr",
    description="Multicorps",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://github.com/renaudf/multicorps",
    packages=['multicorps'],
    install_requires=['numpy',
                      'scipy',
                      'matplotlib', 
                      'pyvista'],  # max version for python3.5 : matplotlib<=3.0.0
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: GPL 3",
        "Operating System :: OS Independent",
        "Topic :: Scientific/Engineering :: Mathematics"
    ],
    python_requires='>=3.5',  # Tested from python > 3.5
)