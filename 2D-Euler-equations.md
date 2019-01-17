# Example 3: 2D Euler equations

In this problem we define a two-dimensional mesh and describe the Euler equations in 2D.
The source for this example can be found [here.](https://github.com/LLNL/pyranda/blob/master/examples/tutorials/Euler2D.py)

## 1- Import pyranda, etc
```python
from pyranda import pyrandaSim, pyrandaBC
from numpy import pi
```

## 2- Initialize a 2D mesh using a mesh dictionary
```python
mesh_options = {}
mesh_options['x1'] = [ 0.0    , 0.0     , 0.0 ]
mesh_options['xn'] = [ 2.0*pi , 2.0*pi  , 1.0 ]
mesh_options['nn'] = [ 64     , 64      ,  1  ]

ss = pyrandaSim('sod',mesh_options)

ss.addPackage( pyrandaBC(ss) )
```
Note that the range and discretization of the mesh is defined by beginning position (`x1`), end position (`xn`), and number of points ('nn') in the x, y, and z directions.  The len should always be 3 for these arrays, even for non-3D problems.  The `nn` value should be 1 if that dimension is excluded.  Rather than passing a string as the second argument of the `pyrandaSim` this dictionary is passed.

## 3- Define the 2D Euler equations
```python
eom ="""
# Primary Equations of motion here
ddt(:rho:)  =  -ddx(:rho:*:u:)                  - ddy(:rho:*:v:)
ddt(:rhou:) =  -ddx(:rhou:*:u: + :p: - :tau:)   - ddy(:rhou:*:v:)
ddt(:rhov:) =  -ddx(:rhov:*:u:)                 - ddy(:rhov:*:v: + :p: - :tau:)
ddt(:Et:)   =  -ddx( (:Et: + :p: - :tau:)*:u: ) - ddy( (:Et: + :p: - :tau:)*:v: )
# Conservative filter of the EoM
:rho:       =  fbar( :rho:  )
:rhou:      =  fbar( :rhou: )
:rhov:      =  fbar( :rhov: )
:Et:        =  fbar( :Et:   )
# Update the primatives and enforce the EOS
:u:         =  :rhou: / :rho:
:v:         =  :rhov: / :rho:
:p:         =  ( :Et: - .5*:rho:*(:u:*:u: + :v:*:v:) ) * ( :gamma: - 1.0 )
# Artificial bulk viscosity (old school way)
:div:       =  ddx(:u:) + ddy(:v:)
:beta:      =  gbar(abs(ring(:div:))) * :rho: * 7.0e-2
:tau:       =  :beta:*:div:
# Apply wall BC's
bc.extrap(['rho','Et'],['x1','xn','y1','yn'])
bc.const(['u','v'],['x1','xn','y1','yn'],0.0)
:umag: = sqrt( :u:*:u: + :v:*:v: )
"""

# Add the EOM to the solver
ss.EOM(eom)
```
The above Euler equations are solved with "wall" like boundary conditions.

## 4- Give the Initial Conditions
```python
ic = """
rad = sqrt( (meshx-pi)**2  +  (meshy-pi)**2 )
:gamma: = 1.4
:Et:  = gbar( where( rad < pi/2.0, 1.0/(:gamma:-1.0) , .1 /(:gamma:-1.0) ) )
:rho: = gbar( where( rad < pi/2.0, 1.0    , .125 ) )

# Set the initial conditions
ss.setIC(ic)
```

## 5- Advance the problem
```python
# Approx a max dt and stopping time
dt = .01
tt = .75
time = 0.0
while tt > time:
    time = ss.rk4(time,dt)
```

## 6- Plot the pressure field
```python
ss.plot.figure(1)
ss.plot.clf()
ss.plot.contourf('umag',16)
```
![](https://github.com/LLNL/pyranda/blob/master/docs/images/Euler2D.png)
