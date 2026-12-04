Rotation Utilities – MATLAB Guide

1. Place the functions somewhere MATLAB can find them

Option A — Place your script in the same folder as the functions
If your script myscript.m is in the same folder as e.g. EUaxisAngle2DCM.m, MATLAB finds it automatically.

Example folder layout:
project/
    axisAngleToDCM.m
    otherFunction1.m
    otherFunction2.m
    myscript.m

Option B — Add the folder to the MATLAB path
If your script is elsewhere:

    addpath('path/to/rotation_functions_folder')


2. Verify the functions are visible to MATLAB

Inside MATLAB, run:

    which EUaxisAngle2DCM

If MATLAB prints a valid path, the function is ready. If MATLAB reports 'not found', adjust your folder or path accordingly.
