# Wrapper checks

Run the CMA-ES regression test:

    python -m unittest discover -s summa_python_wrapper/tests -v

The regression test verifies partial-generation handling in CMA2.

End-to-end integration testing requires a compatible compiled libsumma.so, valid basin configuration and appropriate runtime environment.

Use the supported optimizer scripts for short integration tests before production calibration.
