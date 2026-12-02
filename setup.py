from setuptools import Extension, setup

setup(
    ext_modules=[
        Extension(
            "centatom._fast_kmer",
            ["centatom/_fast_kmer.c"],
            optional=True,
        )
    ]
)
