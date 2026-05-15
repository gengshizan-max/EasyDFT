"""Entry point for Streamlit Cloud deployment.

Streamlit Cloud auto-detects a `streamlit_app.py` at the repo root and runs
it as the main script. This file just delegates to the actual GUI module.
"""

from easydft.gui import main

main()
