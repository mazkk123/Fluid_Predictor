# Fluid_Engine
Using a mixture of different Langrangian fluid solver methods,
this project aims to be a comprehensive fluid solver involving
9 different fluid solver algorithms. 

## The app
`python/fluid_app` is a rewrite that runs in the browser, on a desktop or an
iPhone. It simulates up to a million particles, plays them back, forecasts the
motion with AI and exports the result.

```
cd python
pip install -r requirements.txt
python -m fluid_app
```

The first run takes some extra seconds while the solvers are compiled. The
computer running this command does the simulating, the browser only shows it.

**Standalone:** each push builds the app for Windows and Mac with Python and
ffmpeg inside, see *Actions > Standalone app* on GitHub. Download the one for
your computer, at the bottom of the newest run (this needs a GitHub login).
On Windows, extract the zip and open `Fluid Predictor.exe`. On a Mac, open the
disk image and drag the app to Applications. The builds are not signed, so the
first time Windows asks for *More info > Run anyway*, and macOS for *System
Settings > Privacy & Security > Open Anyway*. Closing the window quits the app.
To build it yourself: `pip install pyinstaller pillow`, then
`pyinstaller standalone/fluid.spec` in the `python` folder.

**On an iPhone:** start with `python -m fluid_app --lan` and open the printed
link in Safari on the same Wi-Fi. Share > Add to Home Screen gives it an icon.
The link holds a key that keeps others out, but the connection is not
encrypted, so use a network you trust.

| Panel | What it does |
| --- | --- |
| Scene | Presets, particle count, fluid bodies, tanks, colliders that can move |
| Physics | 10 solvers, fluids, forces, time stepping, heat, neighbour searches, kernels |
| View | Spheres and dots coloured by any attribute, or a lit water surface |
| Analyse | Energy, speed, compression and compute time for each frame |
| Predict | AI forecast, and a one-frame test of the same kinds of model |
| Export | Houdini, PLY, VTK, USD, XYZ, CSV, JSON, text, NumPy, OBJ and STL meshes, distance field, image, video, and import. Projects (`.aim`) |

### Several fluids
A scene holds up to six fluids, each with its own density, viscosity and colour
(Physics > Fluids). "Fluids mix" gives every particle a share of each fluid:
heavy fluids sink through light ones ("Separation") and all spread into each
other ("Spreading"), while the amount of every fluid stays the same. It works
with every solver except FSISPH, which keeps fluids apart. Colours blend in all
views, renders and OBJ files. The shares are exported as `fraction1`,
`fraction2` and so on, and Analyse charts the mean height of each fluid and how
well they are mixed. Presets to try: Ink in water, Mixing phases, Oil and water.

### Surface, light and shading
The surface is a signed distance field built from the particles and cut by the
tank and colliders. Pick how it is shown under View > Surface:

- **Marching cubes** and **surface nets** make a triangle mesh, which can be
  exported as OBJ or STL.
- **Distance field** ray marches the field itself, with refraction, soft
  shadows and see-through water. It is the heaviest choice for a phone. The
  field can be exported for ParaView.

Materials (water, glossy, matte, metal), light direction, height and strength,
ambient light, shadows and contact shading can be adjusted.

### Project files (.aim)
"Save project" writes one `.aim` file with every frame, the AI forecast and all
settings: scene, physics, view, lighting, camera, AI and export options. Opening
it brings all of that back, and the simulation can carry on from its last frame.

"Save settings" writes a small `.aim` file without frames. "Import settings"
takes only the settings from any `.aim` file and keeps the current results.
 A trained model and the one-frame
test are not stored. The file is a zip of JSON and NumPy arrays, described in
`python/fluid_app/project.py`. Other programs use the ending `.aim` for
unrelated files, such as CT scans, which cannot be opened.

### Browser edition
`python/fluid_app/static/web.html` is a smaller edition that needs no Python: a
solver in JavaScript (`sim.js`) runs on the phone or computer that opens it. It
has the viewer, lighting, several fluids that can mix and `.aim` settings, but
no heat, AI forecast or data export. Recording a video or saving a picture works
when it is opened as a Claude artifact. To host it, put `web.html` (as `index.html`),
`app.css`, `web.js`, `view.js`, `ui.js`, `aim.js`, `sim.js` and `scenes.json` in
one folder of any static web host.

### AI forecast
A model learns from the frames of a run how each particle reacts to its
neighbours and the walls. It then moves the fluid by itself, feeding its own
output back in, without the solver. It can be tested against frames it has not
seen, or continue past the end of the run. "Keep volume" adds a small physics
correction after every AI step. Without it the forecast is the model alone.

It works with the frames of every solver. "Previous frames" sets how many of the
latest frames the model sees at once. During training it also forecasts short
stretches of the run and learns from its own errors, which makes long forecasts
more accurate.

A model knows only the run it learned from, and its error grows with every
frame. For small scenes it is not always faster than the solver.

### Rendering
Export > Render draws finished pictures of the fluid from the current view:
one image, a PNG sequence or an MP4 video. It works frame by frame at the
chosen size (up to 8192 pixels a side), so a large scene takes longer but never
skips a frame. Background, frame range, smooth edges and a turning camera are
options, and a transparent background suits compositing. The browser does the
drawing, so keep its page open. MP4 uses ffmpeg, which
`requirements.txt` installs.

### Scripts
The Script panel steers a simulation with Python:

```python
def start(sim):          # once, before the first frame
    sim.params["gravity"] = -3.7

def step(sim, dt):       # before every solver step
    sim.v[:, 0] += 2 * dt * np.sin(5 * sim.time)

def frame(sim):          # after every frame
    print(sim.frame, sim.x[:, 1].max())
```

`sim.x`, `sim.v`, `sim.T` and, when fluids mix, `sim.mix` can be changed, `sim.ids` tells which particle a
row holds, and `sim.data` is a dict that lasts for the run. The panel has
examples and the full list. An error names the line and stops the run.

A script can do anything you can do on your computer, so only run those you
have read. Scripts in an opened `.aim` or scene file start switched off, and
with `--lan` other devices cannot run any unless you add `--scripts`, which
gives everyone with the link that power.

### Without the interface
```
python -m fluid_app simulate "Dam break" --particles 100000 --frames 200 --export ply usda --out frames
python -m fluid_app simulate scene.json --forecast 50 --export geo aim
python -m fluid_app simulate "Dam break" --script wind.py --export ply
```

### Tests
```
pip install -r requirements-dev.txt
python -m pytest fluid_app
```

The earlier desktop app (`python/widgets`, `python/Fluid_Calculations` and the
folders beside them) is unchanged. FBX and Alembic are not supported in the new
app, USD takes their place for animated points.

## Weighting Kernels
In an SPH approximation of fluids, different weighting 
kernels are used as approximators for computing various
forces within a neighbourhood vicinity of a particle in
the system.

### KGC - Kernel Gradient Correction
In large scale simulations and for SPH stability, KGC
is required to reduce weighting kernel steps from being 
too large by rescaling them based on a kernel correction 
factor.

### Poly 6 
For mass density and surface tension calculations the poly
6 kernel is used and generates the most stable results.

### Spiky
The spiky kernel type is mostly used for pressure force and
pressure calculations based on extensive experimentation.

### Viscosity
As the name suggests, the viscosity kernel is used to 
approximate the viscosity force/ laminar viscosity that
is acting on a particle.

### Cubic Spline
Some SPH implementations choose to use a full Cubic Spline
approximation, whereby all force computations utilize a
cubic spline weighting kernel in their calculations.

## Forces
A variety of physical forces exist per particle which
contrbute to their velocity and position staps between
timesteps

## Presure Forces
These are unknown forces that exist between particles
contributing to their intermolecular state.

### Pressure

## Advective Forces
These forces contribute to the general flow of a particle
by affecting its velocity and position.

### Viscosity
This determines the clumping between particle neighbourhoods
in the system. It is the intermolecular friction that 
exists between particles which determines whether a fluid 
appears water like or globular.

#### Artificial Viscosity
An artificial viscosity term can be added in certain situations
to ensure better stability in the simulation

#### Laminar Viscosity
this is the main type of viscosity that exists for laminar 
fluid flows. These type of flows are quite stable and non
turbulent.

### Thermal Diffusion
This force determines how a fluid should react in different
temperatures and should the fluid expand in these cases.

### Buoyancy
A force that controls the upward trajectory of the fluid. 
Liquids have no buoyancy and therefore stick to the ground.
Buoyant fluids such as gasses rise and diffuse through a 
containing space due to the contribution of this force.

### Surface Tension
This is the friction that exists between the fluid and a 
solid boundary wall. Controlling this force can create splashy
or more subdued droplets when a fluid is poured or dropped
onto another fluid interface.

### Body Forces
Additional body force exists to provide the fluid with some
mass and initial density when it reacts with different interfaces.

## Fluid Models
Below are the fluid models used within this framework
to the user's disposal.

### SPH - Smooth Particle Hydrodynamics
The first implementation type is using the average
SPH model with different nearest neighbour search algorithms
to the user's disposal. The algorithm works by using 
weighting kernels to approximate the average physical forces
present between different neighbourhood clusters of 
particles approximated using a nearest neighbour search
algorithms and hash tables.

### Multi SPH - Mixing particles with attributes
A multi SPH approach introduces the presence of different 
attributes in the traditional SPH approach to fluids. Instead
of treating fluids of uniform mass, mass density and physical
forces, particles within a neighbourhood are split further
into different phases within the same neighbourhood. Further 
computations are applied when particles with different attributes
coexist in the same neighbourhood cluster

### WCSPH - Weakly Compressible SPH
This method extends the computations undertaken in the traditional
SPH by guaranteeing better density fluctuation and advanced time
step computations. By doing so, it ensures that fluids can achieve,
not a fully incompressible state, but one that is weakly 
compressible and accurately depicts time stepping and density 
fluctuations for more particles. 

### PCSPH - Predictive Corrective SPH
Pressure instability is commonplace with the traditional SPH 
approximation of fluids. To achieve further fluid incompressibility,
velocity and position values are first used to predict pressure 
and pressure force. While density error of the fluid is within a  
threshold, pressure correction values are added to the pressure until 
this condition is invalidated. The benefit of this approximation is to 
stabilize pressure between discrete time steps within the simulation.

### LPSPH - Local Poisson SPH
Another implementation that improves pressure instabilities between
time steps to further achieve incompressibility. In contrast to 
the PCSPH approximation, this implementation categorizes particles 
within a local domain into pressure neighbourhoods of a particle. 
Delineating particles beyond this threshold as far, and those within
as near. In addition to the traditional SPH scheme, if the density
error is within a threshold, computations on far and near particles within
their respective pressure neighbourhoods are undergone. The sum of
individual pressures is added to the main pressure calculation as
the compensation step to ensure pressure stability.

### IISPH - Implicit Incompressible SPH
To ensure the simulation of inviscid incompressible fluids, 
pressure correction is applied whenever density error surpasses a certain
error threshold. This ensures the incompressibility condition,
by maintaining fluid density as close to the target fluid density as 
possible. Using an implicit velocity advection amd pressure 
correction steps to ensure this stability is maintained.


### FSISPH - Fluid Solid Interface SPH
Enforcing incompressibility and density variance near interfacial
regions in mixing fluids is a limitation of the traditional SPH
model. Here, intermediate velocity, slip conditions and conservative
diffusion is introduced near interfacial mixing regions to precipitate
more turbulent behaviour when different fluids mix together.

### DFSPH - Divergence Free SPH
In this model, there is better splashy behaviour near solid
boundaries. 2 additional correction steps are undertaken 
before every velocity update which ensure that divergence is
zero and predicted densities match the rest density of the fluid
in question.

### VCSPH - Vorticity Confinement SPH
An extended version of the DFSPH model, which introduces a vorticity
step using the curl of the fluid and a stream function to update 
velocity based on the vorticity of the fluid. Using the last velocity 
update step in the DFSPH model, we compute vorticity and stream 
function forces and reupdate velocity values based on these. This
structure also implements look-up tables for weighted kernels for faster
computation times.

### PBF - Particle Based Fluid
Another model which introduces vorticity confinement and a constraint 
function to the fluid. As a result, particles are more close together 
when solid objects are dropped into the fluid tank. An XSPH viscosity 
term is also introduced to ensure more coherent motion.

# Neighbourhood search algorithms

## Spatial Hashing
This nearest neighbour search algorithm is the most
memory optimized using O(1) complexity. It spatially 
partitions a grid of particles based on cell size and
particle separation amounts. Particles hashed to the same
cell are considered neighbourhood pairs and this is 
computed per frame and on initialization of the simulation

## Squared Distance 
The simplest to implement but the most performance un-
optimized method with O(n^2) complexity. Particles within
a certain squared distance threshold of one another are 
candidates to be neighbourhood pairs. The computational 
complexity of this method is because finding a neighbouring
pair requires one to search all particles in the system 
during simulation.

## Compact Hashing
Very similar to the Spatial Hashing algorithm, but particle
data is stored into linked lists instead of generic list
datatypes. The benefit of this implementation is towards
performance and stability of the SPH simulation. Using linked
lists removes any unused data spaces between hashed particles
to the same list using a traditional Spatial Hashing approach.

# Time Stepping

## Normal time steps
In traditional time stepping, velocity and positions calculations
are computed per particle basis using a constant incremental time
step amount delta t.

### Euler Cromer
This basic time step implementation suggests that particle 
velocities should be updated based on the sum of all forces divided
by the mass of a particle in question. Then using this acceleration
to update a particle's velocity and position linearly

### Leap Frog
Through this approach, time steps are calculated in 1/2 steps 
forward and backward. Velocity has to be precomputed, which is then
used further to approximate position and velocity in a frame and half
time based on a frame and a half before.

### Verlet
This scheme uses the acceleration of a particle in a full time 
step forward added with the current acceleration at this time step
to approximate the velocity and position at the next time step
for a particle.

## Adaptive Time Stepping
In adaptive time stepping, to consider the amount that a particle
should be able to move between a time step, a further CFL - Couratt
Fredewy Levy condition states that the time step delta t between 2
frames should not be greater than the maximum cell size spacing 2
particle cell neighbourhoods in the system. The CFL condition has to
be satisfied for larger scale simulations operating near boundary walls.

### Regional/Independent Time
With this time stepping technique, delta t is instead approximated
using the average mass density divided by the cell length separating 2
particle neighbourhoods. This is multiplied by a CFL factor to constrain
the allowed position of a particle to be within a reasonable scale, and 
not beyond the cell spacing amount.

### Runga Kutta

# Multithreading and parallelization
This project uses multi-threading and multiprocessing by 
using the python Threading and queue libraries to distribute 
force computations across multiple threads and processes, then 
reassemble the value computed the quickest. In the future, a 
GPU implementation with CUDA is expected to attain even faster
results and simulate greater numbers of particles.

## Importing data
It is important that data from other packages are 
imported back into this application as either txt or 
JSON formats as well. Failure to do so can cause 
numerical instabilities in the calculations implemented
into the application.








