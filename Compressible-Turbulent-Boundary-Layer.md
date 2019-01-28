# Compressible Turbulent Boundary Layer

Pyranda is capable of solving computationally intensive flows, with millions (perhaps billions?) of grid points.  This example uses a mesh with > 3.2 million points to solve LES of a compressible turbulent boundary layer.

An advanced inlet boundary condition is used (Digital Filtering) which helps to establish a spatially evolving turbulent boundary layer.

This case can be [found](https://github.com/LLNL/pyranda/blob/master/examples/TBL3D.py) in the examples directory and was run on 256 processors for approximately 30 minutes to generate 2-3 flow through times.  

## Inflow boundary conditions for turbulent boundary layer
```python
# Incoming BL data
TBL = pyrandaTBL(ss)
BL_data = {}
BL_data['umean']  = 'TBL_data/umean.dat'
TBL.Nbuff = 20 * 2
TBL.BL_data = BL_data
TBL.U_in    = u0 / 18.93   # Max val data / mean flow u0 in pyranda
TBL.del_BL  = 2.5 / 100.0  # Data val at BL / physical location
TBL.tauX    = 2.5
ss.addPackage( TBL )
```

## Loading in equations of motion from the pyranda equation library

Since all that is needed to define a system of equations is a string, it is easy to re-use these.  In the  [equation_library.py](https://github.com/LLNL/pyranda/blob/master/examples/equation_library.py) file, the user can load in equations of motion with one line of code, as is done in this example.  Note, here we are using the "directional euler equations" which employ a directional form of aritificial bulk viscosity and which have explicitly written out the general curvilinear coordinate system transformation.


```python
# Import 3D Euler-curvilinear
from equation_library import euler_3d_dir as euler_3d
```

## Appending to your EOM

To add specific boundary conditions to your EOM, simply append to the text string.  In this example, we use the "BoundaryCondition" package and then write a custom operator which serves as a "sponge region" for sub-sonic outflow.  The sponge damps out the flow in the x-coordinate direction, only near the boundary using the "gbarx" function.

```python
euler_3d += """
bc.const(['u','v','w'],['y1'],0.0)
bc.extrap(['rho','p'],['y1','yn'])
bc.extrap(['rho','p'],['xn'])
bc.const(['rho'],['x1'],rho0)
bc.const(['p'],['x1'],p0)
TBL.inflow()
# Sponge outflow
:wgt: = ( 1.0 + tanh( (meshx-Lx*(1.0-0.025))/ (.025*Lx) ) ) * 0.5
:u: = :u:*(1-:wgt:) + gbarx(:u:)*:wgt:
:v: = :v:*(1-:wgt:) + gbarx(:v:)*:wgt:
:w: = :w:*(1-:wgt:) + gbarx(:w:)*:wgt:
bc.extrap(['u','v','w'],['xn'])
```

## Plot of U at late time
Note the turbulent inflow (left side, digital filtering) takes time time settle to an equilibrium boundary layer and note the outflow (right side, "sponge") boundary condition.

![](https://github.com/LLNL/pyranda/blob/master/docs/images/TBL.png)