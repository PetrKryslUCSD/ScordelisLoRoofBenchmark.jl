# ScordelisLoRoofBenchmark.jl

The barrel vault (Scordelis-Lo) roof benchmark implementation. Refer to the [paper](https://doi.org/10.1016/j.cma.2026.119640)
for details.

## Running

First of all, one needs an installation of [Julia](julialang.org).

The following instructions assume the user is located in the shell within the `ScordelisLoRoofBenchmark`
folder. 

Run the file `driver.jl` like this to obtain help:
```
julia --project driver.jl --help
```
The output should be
```
PS C:\Users\pkonl\repos\ScordelisLoRoofBenchmark.jl> julia --project=. .\driver.jl --help
usage: driver.jl [-v VERBOSITY] [-t THICKNESS] [-N N] [-n NREF]
                 [-m MESH] [-s SUPPORT] [-e ELEMENT] [-c COMPUTE] [-h]

optional arguments:
  -v, --verbosity VERBOSITY
                        Verbosity level (0 = quiet, 1 = info, 2 =
                        debug) (type: Int64, default: 1)
  -t, --thickness THICKNESS
                        Thickness of the shell (type: Float64,
                        default: 0.25)
  -N, --N N             Numbers of edges along the diaphragm (type:
                        Int64, default: 4)
  -n, --nref NREF       Number of refinements (for extrapolation
                        study, 3 or 4 (for uncertainty
                        quantification); 1 = no refinement) (type:
                        Int64, default: 4)
  -m, --mesh MESH       Mesh type (uniform or biased) (default:
                        "biased")
  -s, --support SUPPORT
                        Support type (soft or hard) (default: "hard")
  -e, --element ELEMENT
                        Element type (q4rs or t3ff) (default: "q4rs")
  -c, --compute COMPUTE
                        Compute type (deflection, resultants, plots)
                        (default: "")
  -h, --help            show this help message and exit

PS C:\Users\pkonl\repos\ScordelisLoRoofBenchmark.jl> 
```

One can control 
- What to compute (deflection, resultants, plots).
- Thickness of the shell (0.25 is the usual value assumed for this benchmark). See the caveat at the bottom.
- Support over the diaphragm (hard or soft).
- The number of finite element edges along the diaphragm edge.
- Finite element to employ (quadrilateral q4rs or triangle t3ff).
- The mesh type  (biased or uniform).
- The number of refinements of the mesh (4 to get the results with 
    uncertainty quantification in the form of a 95% confidence interval).
    The refinements are by bisection.
- The verbosity of the output (0=minimal, 1=more verbose).

Any command will activate and instantiate the environment,
which may lead to a longish pre-compilation period.

To compute just the deflection at the point B (i.e. the 
midpoint of the free edge), run the following:
```
julia --project=. driver.jl -c deflection
```
This command is executed with the default settings.
The following output will be printed:
```
[ Info: Argument values:
[ Info:   thickness = 0.25
[ Info:   support = hard
[ Info:   compute = deflection
[ Info:   nref = 4
[ Info:   N = 4
[ Info:   element = q4rs
[ Info:   mesh = biased
[ Info:   verbosity = 1
[ Info: Thickness: 0.25
[ Info: Number of elements along the diaphragm: [4, 8, 16, 32]
[ Info: Code: scolo-0.25-hard-biased-q4rs-N=4-nref=4
[ Info: Computing deflection...
[ Info: Element: q4rs; Support: hard; Mesh: biased, 4 elements per side
[ Info: Number of nodes: 45; Number of elements: 32
[ Info: Deflection at B: -0.2422878
[ Info: Element: q4rs; Support: hard; Mesh: biased, 8 elements per side
[ Info: Number of nodes: 153; Number of elements: 128
[ Info: Deflection at B: -0.2734585
[ Info: Element: q4rs; Support: hard; Mesh: biased, 16 elements per side
[ Info: Number of nodes: 561; Number of elements: 512
[ Info: Deflection at B: -0.2956865
[ Info: Element: q4rs; Support: hard; Mesh: biased, 32 elements per side
[ Info: Number of nodes: 2145; Number of elements: 2048
[ Info: Deflection at B: -0.3001039
┌ Info: Deflection extrapolation stored in 
└       scolo-0.25-hard-biased-q4rs-N=4-nref=4-deflection_extrapolations.json
```

To choose some different values for the parameters, use the argument flags. For instance:
```
julia --project=. driver.jl -s hard -e t3ff -N 16 -c deflection
```
will select hard simple support over the diaphragm, the triangle element,
and the initial mesh will have 16 edges along the diaphragm and 2*16 edges axially.
The deflection will be calculated (`-c deflection`).
This time, the printouts will be:
```
[ Info: Argument values:
[ Info:   thickness = 0.25
[ Info:   support = hard
[ Info:   compute = deflection
[ Info:   nref = 4
[ Info:   N = 16
[ Info:   element = t3ff
[ Info:   mesh = biased
[ Info:   verbosity = 1
[ Info: Thickness: 0.25
[ Info: Number of elements along the diaphragm: [16, 32, 64, 128]
[ Info: Code: scolo-0.25-hard-biased-t3ff-N=16-nref=4
[ Info: Computing deflection...
[ Info: Element: t3ff; Support: hard; Mesh: biased, 16 elements per side
[ Info: Number of nodes: 561; Number of elements: 1024
[ Info: Deflection at B: -0.2741447
[ Info: Element: t3ff; Support: hard; Mesh: biased, 32 elements per side
[ Info: Number of nodes: 2145; Number of elements: 4096
[ Info: Deflection at B: -0.2938478
[ Info: Element: t3ff; Support: hard; Mesh: biased, 64 elements per side
[ Info: Number of nodes: 8385; Number of elements: 16384
[ Info: Deflection at B: -0.2994373
[ Info: Element: t3ff; Support: hard; Mesh: biased, 128 elements per side
[ Info: Number of nodes: 33153; Number of elements: 65536
[ Info: Deflection at B: -0.3009341
┌ Info: Deflection extrapolation stored in 
└       scolo-0.25-hard-biased-t3ff-N=16-nref=4-deflection_extrapolations.json
```

To compute the resultants and their extrapolations, use this command line:
```
julia --project=. driver.jl -s hard -e t3ff -N 16 -c resultants
```
This will result in a voluminous output. To suppress that output, add `-v=0`:
```
julia --project=. driver.jl -s hard -e t3ff -N 16 -c resultants -v=0
```
That will result in the more manageable output
```
[ Info: Computing resultants...
[ Info: Resultants along edges saved to CSV files.
[ Info: Computing extrapolations...
┌ Info: Membrane force resultant extrapolations saved to 
└       scolo-0.25-hard-biased-t3ff-N=16-nref=4-n_extrapolations.json.
┌ Info: Membrane force resultant extrapolations saved to 
└       scolo-0.25-hard-biased-t3ff-N=16-nref=4-m_extrapolations.json.
┌ Info: Shear force resultant extrapolations saved to 
└       scolo-0.25-hard-biased-t3ff-N=16-nref=4-q_extrapolations.json.
[ Info: Use --compute=plots to generate plots.
```
Inspect the json files to discover how the resultants converged at the four corners
and within the interiors of the edges.

For instance, these are the first few lines of `scolo-0.25-hard-biased-t3ff-N=16-nref=4-q_extrapolations.json`:
```
{
  "A": {
    "1": {
      "success": true,
      "q_star": 9.709531307945046,
      "q_star_ci": 35.4399827999051,
      "beta_star": 0.7560904315690566,
      "beta_star_ci": 0.2813843985168497,
      "edat": [
        {
```
The data here is for the corner A, component of the shear force number 1.
`q_star` is the estimate of the true solution, `q_star_ci` is the estimate 
of the confidence interval halfwidth such that the solution is
`q_star` +/- `q_star_ci`. `edat` is the complete data from which the extrapolation 
and the estimation of the confidence interval was performed.

Plots of the resultants along the edges can be produced using the command line:
```
julia --project=. driver.jl -s hard -e t3ff -N 16 -c plots 
```
Note that this command can only be issued after CSV data files
have been generated by the command with `-c resultants`, not before.

*Warning*: A LaTeX installation is required to generate the plots, 
so an error will be reported if no LaTeX distribution could be detected.

## Files

* Bundled:
    - Project files (`Project.toml`, `Manifest.toml`).
    - Julia driver (`driver.jl`).
    - Auxiliaries (`.gitignore`, `LICENSE`, `README.md` - this file).
    - Source folder (`src`). The complete source code of the solution may be found in the file `ScordelisLoRoofBenchmark.jl`,
      and in its dependencies (`FinEtools.jl` and `FinEtoolsFlexStructures.jl`).


* Generated:

The names of all these files start with `scolo-`:

    - JSON files (`.json`). Generated by the `-c deflection` and `-c resultants` runs.
    - [Paraview](https://www.paraview.org) files (`.vtu`). Generated by the `-c resultants` run.
    - CSV files (`.csv`). Generated by the `-c resultants` run.
    - PDF files (`.pdf`).  Generated by the `-c plots` run.

## Published results

The results published in the [paper "Barrel Vault (aka Scordelis-Lo roof) Benchmark"](https://doi.org/10.1016/j.cma.2026.119640), 
accepted on 11/26/26 by the journal Computer Methods in Applied Mechanics and Engineering, 
are obtained with the following commands:
```
julia --project=. driver.jl -s hard -N 128 -e q4rs -c deflection
julia --project=. driver.jl -s hard -N 128 -e q4rs -c resultants
julia --project=. driver.jl -s hard -N 128 -e q4rs -c plots
```
and
```
julia --project=. driver.jl -s soft -N 128 -e q4rs -c deflection
julia --project=. driver.jl -s soft -N 128 -e q4rs -c resultants
julia --project=. driver.jl -s soft -N 128 -e q4rs -c plots
```

## Note on other thicknesses

It is possible to compute solutions for other thicknesses than the default one,
t=0.25 (this corresponds to the aspect ratio of 100). In particular, it is
possible to compute solutions of much thinner shells. However, caution should
be exercised: to compute *resolved* solutions of boundary layers for a much
thinner shell will be very difficult! Recall that the dimension of the boundary
layer is roughly proportional to the thickness of the shell, and hence an
extremely refined mesh will be needed.
