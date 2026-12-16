@echo off
cd /d "%~dp0"
set "PYTHONPATH=%CD%\.deps"
python -m streamlit run app.py --server.address localhost --browser.gatherUsageStats false
pause
