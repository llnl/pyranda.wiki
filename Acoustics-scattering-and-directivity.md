[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/drive/1vvVtmau6NZdIbS01fdk4_QH0HCLDtr2B)

In this example, the immersed boundary package is used to simulate acoustic reflection off a cylinder.  A curvilinear mesh is used and introduce the "field" boundary condition and the "Probes" package.  This example also demonstrates the ease of "code steering" or incorporating state/time dependent flow of the simulation.

### Adding an inflow BC for acoustics source
A mesh variable called "inlet" in created which is a space/time dependent function which specifies.  This variable is then scaled 
```python
eom += """
:inlet: = where( s0*simtime > (meshx+4.*pi) , p0*.01*sin( (simtime-(meshx+4.*pi)/s0) / 3.0 * 2.0*pi*k0 ), 0.0 )
bc.field(['p'],  ['x1','xn','y1','yn'],p0 + :inlet:)
bc.field(['rho'],['x1','xn','y1','yn'],rho0 + :inlet:/(s0*s0))
bc.field(['u'],  ['x1','xn','y1','yn'],:inlet:/(s0*rho0))
"""
```

### The probe package
Python (and numpy) make interpolation fairly quick and easy.  The "Probes" package can be used to make sets of probes which can then be queried as the simulation is run to create time histories.  Probes are only implemented in 2D (for now) and are added by giving the coordinates of the desired probes.
#### Making probes
```python
# Make a probe set for diagnostics
nProbes = Npts
theta = numpy.linspace(0,2.0*numpy.pi,nProbes+1)[:-1]
R0 = 5.0
x = R0 * numpy.cos( theta )
y = R0 * numpy.sin( theta )
probes = pyrandaProbes(ss,x=x,y=y,z=None)
```

#### Updating probe values
Values of pressure ('p') at the probe locations can collected by using the 'get' function.
```python
prb = probes.get('p')
```


### Code steering example
Since direct control of the simulation is assumed in the python script, users can specify time or state dependent conditionals which then guide or alter the simulation.  In this example, we want to sample the value of the pressure field at the probe location with a uniform spacing in time.  However, we only want to begin sampling after the flow is developed, or after t=20 and end sampling at t=30.  The dt we used is the min dt for 18 < t < 20.  The coding for this would be:
```python
    if (time > 18.0) and (time < 20.0):
        dtSample = min( dt, dtSample)
        

    if time > 20.0:
        dt = dtSample
        prb = probes.get(pvar)
        pressure.append( prb )
```
The "pressure" variable is a simple list that we can append to and use later for plotting.

### Custom plotting and functions
At times, the pyranda.plot class wont have the functionality the user needs for their problem.  Its possible to directly use matplotlib.pyplot for such cases, though putting everything behind a MPI master check is recommended.  Here we plot the directivity (the peak of the FFT of the pressure signal as a function of incident angle) which relies on a custom function "spec_1d" and a pyplot using the option ```projection='polar'```.
```python
nTimes = len(pressure)
pdata = numpy.array( pressure )

amp = numpy.zeros(nProbes)
for d in range(pdata.shape[1]):
    data = pdata[:,d]
    p1d = spec_1d( data-numpy.mean(data) ,han=True)
    amp[d] = numpy.sqrt( numpy.max(p1d) )

if (ss.PyMPI.master):
    plt.figure(3)
    ax = plt.subplot(111, projection='polar')
    ax.plot(theta, amp)
```

### Directivity and Contour Plots
Running the test case with the '128' option give the following results.

![](https://github.com/LLNL/pyranda/blob/master/docs/images/pressure.png)

![](https://github.com/LLNL/pyranda/blob/master/docs/images/directivity.png)
