## 4A2 - Computational Fluid Dynamics
Example and complete code for the IIB module

## Getting started
This directory contains all Fortran source files of the skeleton code.
"solver.f90" is the main program, each of the other .f90 files contains one
subroutine. It also contains the Python files for creating the test cases and
analysing the output of the solver.

## Example Fortran program  
This repository also contains an example program to calculate the advection of a
scalar variable "phi". Study all of the lines in "advection.f90" to familiarise
yourself with Fortran. The comments contain instructions for compiling and
executing this program. The output can then be plotted with the Python script
"plot\_advection.py". If you want to refresh your Python knowledge this is also
a good script to study line by line, there are only 11 of them.

## Completing the Euler solver
You need supply the correct lines in the .f90 files where indicated by "INSERT" 
to complete a workable program. The detailed instructions on how to do this are
given in the module handout available on moodle. The lecture notes and guides to
programming Fortran may also be useful.

## Compiling your Fortran program
The compilation of the code is managed by "makefile". Type 
```
make
```
the operating system will compile all the .f90 files into .o files and link the
.o files into an executable "solver.x". 

"make" is a unix bash system command which uses the information in "makefile" to
manage the compilation of executables.
 
There are many benefits of using a makefile. One is that the system only
re-compiles the newly updated .f90 files compared to their compiled .o versions.
That is, if a .f90 file is older than its .o file, the system will do nothing.
This is extremely efficient when dealing with large quantities of code. You may 
like to have a look at the makefile as you'll need to make a couple of changes 
later.

To force a recompile all files, delete all .o files with
```
make clean
```

## Creating a test case
The Python script "generate\_cases.py" can be used to create many different
geometries to model using your CFD solver. For the basic version of the code the
"bend" and "bump" cases form a good starting point. Move to the directory for 
your cases alongside your code directory and then execute the Python script.
```
cd ~/4A2/Cases
python ../Code/generate_case.py bend
```
it will show you a plot of the geometry and generate two input files
"geom\_bend.txt" and "input\_bend.txt"

For the NACA case, set the airfoil's angle relative to the mesh in degrees
using `--alpha`. A positive angle raises the leading edge; the airfoil rotates
about its quarter-chord while the mesh boundaries and inlet-flow direction
remain unchanged:
```
python ../Code/generate_case.py naca --alpha 5
```

## Running your code
Move to the directory with your input files in a terminal tab and execute the
solver. To run the code, type
```
../Code/solver.x < input_bend.txt
```
it will begin solving and print the status of the calculation in your terminal.
If you want to run the solver in the background and save this status to a log
file you should run
```
../Code/solver.x < input_bend.txt > log_bend.txt &
```

## Maintaining your code
If you haven't already, now is a very good time to learn a version control 
system. "Git" is the single most popular method and the university hosted
[Gitlab](https://gitlab.developers.cam.ac.uk/) has many different 
[tutorials](https://docs.gitlab.com/ee/tutorials/learn_git.html) for beginners 
and experienced users.

Alternatively there are some commands written into the makefile. Using
``` 
make save
```
will save your source files into a single compressed file "SaveSrc.tar.gz"
which is easy to transfer to other locations. To partially reverse the process 
type
```
make extract
```
Which restores the original files to a new directory "SaveSrc".

## Analysing your solutions
Four Python scripts are provided to analyse the output of your CFD solver.
"plot\_coord.py" will be the first you can use to plot the mesh created in
Fortran. You can run it on the bend test case with:
```
python ../Code/plot_coord.py bend"
```
Other test cases can be plotted by changing the casename after the script is
called. "plot\_guess.py" is the next that you can use to visualise the initial
guess, it is called in a similar way. Later "plot\_conv.py" can be used to show 
the convergence history, while "plot\_contours.py" shows the solution after a
successful run. This script has some blank sections for you to complete before
it will work.

To make legible full-domain and near-body mesh plots for the NACA airfoil and
turbine C cases, run this from the repository root:
```
python Code/plot_naca_turbine_meshes.py
```
Separate full-domain and near-body plots are saved beside each mesh coordinate
file. Pass `--naca` or `--turbine-c` to use different coordinate files.

To compare NACA mesh quality after 0, 10, 50, and 200 elliptic-smoothing
sweeps, run this from the repository root:
```
python Code/plot_naca_mesh_quality.py
```
The script saves CDF plots for skewness, edge aspect ratio, and cell growth
ratio, plus a close-up of the leading-edge mesh colored by skewness. Growth
ratios include neighboring cells across block interfaces.
The CSV summary reports the median, 95th percentile, and maximum for each
metric and sweep count. Use `--mesh-metric aspect_ratio` or
`--mesh-metric growth_ratio` to color the mesh by a different metric; customize
the sweep counts with `--nsmooth 0 10 50 200`.

To calculate mass-flow, entropy, pressure, temperature, density, Mach, and flow
turning metrics for the Extension C results, run from the repository root:
```
python Code/analyze_extension_c_results.py
```
The script analyzes both NACA and turbine C final solutions and writes
`Cases/Extension C/extension_c_metrics.csv`. Use `--case naca` or
`--case turbine_c` to select one case; the `--naca-input`,
`--naca-solution`, `--turbine-c-input`, `--turbine-c-solution`, and `--output`
options allow different input, solution, and report files. Flow properties are
mass-flux-weighted across the solver's inlet and outlet planes; mass flow is
reported per unit span. The report includes out/in mass-flow, stagnation and
static ratios, entropy rise divided by the gas constant, mass-averaged Mach
numbers, pressure coefficient based on inlet dynamic pressure, and flow angles.

For the NACA case, run a solver sweep over angle of attack from the directory
containing `input_naca.txt`:
```
python ../Code/run_naca_alpha_sweep.py
```
The script saves lift coefficients to `naca_cl_vs_alpha.csv` and plots them in
`naca_cl_vs_alpha.png`. It regenerates the airfoil mesh for each angle and saves
each final solver solution as `out_final_naca_alpha_*.bin`. Keep the inlet angle
in `input_naca.txt` at zero. Use `--alphas` to provide a custom list of angles
in degrees, for example `--alphas -2 0 2 4 6 8 10`.

To compare the CFD lift curve with all supplied Reynolds-number polars and save
an overlay:
```
python ../Code/plot_naca_cl_comparison.py
```
By default this loads every `experimental_data_Re_*.txt` file in the case
directory. Repeat `--reference` to select specific files instead. Despite the
filenames, these reference files contain XFOIL calculations rather than
measured data, and the inviscid CFD solver does not model Reynolds-number
effects.

To run a NACA smoothing-factor sweep and plot the mass-flow-weighted,
nondimensional entropy rise between inlet and outlet, run from the repository
root:
```
python Code/run_naca_sfac_sweep.py \
  --input-file 'Cases/Extension C/sfac/input_naca.txt' \
  --output-dir 'Cases/Extension C/sfac'
```
The script saves `naca_entropy_rise_vs_sfac.csv` and
`naca_entropy_rise_vs_sfac.png` alongside the existing lift-coefficient
sweep outputs. Set the tested values with `--sfac-values`.

To find the highest non-diverging CFL for the NACA case at `sfac=0.25`, run:
```
python Code/run_naca_cfl_sweep.py \
  --input-file 'Cases/Extension C/input_naca.txt'
```
The script starts at CFL `0.8`, sets `sfac=0.25` and the iteration limit to
`12000`, and retains the other settings from the input file. It increases CFL
by `--growth-factor` (default `1.5`) until the solver reports premature
divergence, then bisects the stable/unstable bracket to `--cfl-tolerance`
(default `0.01`). The search assumes stability changes monotonically across
the bracket. If no divergence occurs by `--cfl-max` (default `10`), increase
that limit. The CSV `naca_cfl_stability.csv` records each trial and reports the
highest non-diverging run's mass-flow ratio, outlet entropy rise divided by
the gas constant, CPU time, and iterations run. Per-run logs and the best
non-diverging solution are saved beside the input file, or in `--output-dir`
if specified.

