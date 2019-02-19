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