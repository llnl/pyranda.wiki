# Example 6: Flow past a NACA airfoil

This is another example of using curvilinear meshes in pyranda.  We use python functions from external files which are imported to make the mesh.  The mesh conforms to the body in this case and no immersed boundaries are used.

## 1- Import pyranda and make a mesh
```python
import sys
import numpy 
from pyranda import pyrandaSim, pyrandaBC, pyrandaTimestep

# Make and load an NACA mesh
from omesh import naca_omesh
NACA = '2412'
nx = 300
ny = 100
[xnaca,ynaca] = naca_omesh(NACA,nx,ny,
                           PLOT=False,
                           dr0=.0025,fact=1.05,iS=5,
                           te=.08,teSig=12,dratio=10)

def nacaMesh(i,j,k):
    x = xnaca[i,j]
    y = ynaca[i,j]
    z = 0.0
    return x,y,z

mesh_options = {}
mesh_options['coordsys'] = 3
mesh_options['function'] = nacaMesh

```
Note: when the function "nacaMesh" is passed to the mesh_options dictionary, python implicitly copies the data (xnaca and ynaca) with the function.


## 2- Make the NACA airfoil have slip boundary conditions
```
# Apply boundary conditions
bc.extrap(['u','v','rho','p'],['yn'])   # 'yn' is the outer radial boundary
bc.const(['u'],['yn'],u0)               
bc.extrap(['rho','p'],['y1'])           # 'y1' is the inner surface, the airfoil
bc.slip([ ['u','v']  ],['y1'])
```

## 3- Run problem (fully defined [here](https://github.com/LLNL/pyranda/blob/master/examples/naca_curv.py)) and plot output in Visit.


![](https://github.com/LLNL/pyranda/blob/master/docs/images/naca.png)

