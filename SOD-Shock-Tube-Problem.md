# Example 2- SOD Shock Tube

Here we solve the 1D Euler equations.  Compressibility effects are present in this case and numerical instabilities arise near shock waves.  Artificial viscosity is used to regularize the solution near shocks.
In this tutorial we introduce a pyranda "package" (`pyrandaBC`) which is added to the simulation object.

## 1. Import pyranda packages

```python
from pyranda import pyrandaSim, pyrandaBC
```

## 2. Specify a mesh using pyranda syntax shorthand
```python
ss = pyrandaSim('sod','xdom=(0.0,6.0,200)')
```
This command specifies a 1D domain (since only the 'xdom' option is given) is created with a range from 0 to 6, discretized with 200 equally spaced points.

## 3. Turn on the pyrandaBC package
```python
ss.addPackage( pyrandaBC(ss) )
```
This will allow the `ss` simulation object to access special functions of the package in the parsing language.  In this case we will be using the `bc.const` function.

## 4. Define the Euler equations.
```python
# Define the equations of motion
eom ="""
# Primary Equations of motion here
ddt(:rho:)  =  -ddx(:rho:*:u:)
ddt(:rhou:) =  -ddx(:rhou:*:u: + :p: - :tau:)
ddt(:Et:)   =  -ddx( (:Et: + :p: - :tau:)*:u: )
# Conservative filter of the EoM
:rho:       =  fbar( :rho:  )
:rhou:      =  fbar( :rhou: )
:Et:        =  fbar( :Et:   )
# Update the primatives and enforce the EOS
:u:         =  :rhou: / :rho:
:p:         =  ( :Et: - .5*:rho:*(:u:*:u:) ) * ( :gamma: - 1.0 )
# Artificial bulk viscosity (old school way)
:div:       =  ddx(:u:) 
:beta:      =  gbar( ring(:div:) * :rho:) * 7.0e-2
:tau:       =  :beta:*:div:
# Apply constant BCs
bc.extrap(['rho','Et'],['x1'])
bc.const(['u'],['x1','xn'],0.0)
"""
# Add the EOM to the solver
ss.EOM(eom)
```
Note the usage of `bc.extrap` and `bc.const`.  These functions are available to the parser because the pyrandaBC package has been included.  BCs are applied for all the variables in the first list on all the boundaries in the second list.  The third argument is used when a value is needed.

## 5. Initial Conditions
```python
# Initial conditions SOD shock tube in 1d
ic = """
:gamma: = 1.4
:Et:  = gbar( where( meshx < :pi:, 1.0/(:gamma:-1.0) , .1 /(:gamma:-1.0) ) )
:rho: = gbar( where( meshx < :pi:, 1.0    , .125 ) )
"""

# Set the initial conditions
ss.setIC(ic)
```
The `gbar` function performs a Gaussian smoothing filter on the given field.  This low-pass filter is very diffusive and useful when initializing sharp interfaces.  Above, we use the `where` statement to sharply define the left and right states of the shock tube.  Then the Gaussian filter smoothly blends the solution so Gibbs oscillations don't cause excessive numerical errors at startup.

## 6. Advance the simulation in time
```python
# Approx a max dt and stopping time
dt = 1.0 / 200.0 * 0.75
tt = 1.5

# Start time loop
time = 0.0
while tt > time:
    time = ss.rk4(time,dt)
```

## 7. Plot the data
```python
ss.plot.figure(1)
ss.plot.plot('rho','b.-')
```
The `pyrandaSim` object (`ss` in this example) has built in plotting using matplotlib.  Using the this will ensure plotting work in parallel runs and makes accessing the data quicker than using matplotlib directly.


![](https://github.com/LLNL/pyranda/blob/master/docs/images/SOD.png)

