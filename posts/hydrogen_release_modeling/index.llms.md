Continuing on a [series](../../posts/hydrogen_blending/) of [posts](../../posts/fugitive-hydrogen/) on hydrogen of sorts, this post is on modelling hydrogen releases for risk assessment. Industry in many places, and in Alberta in particular, is looking to hydrogen as a key component of the transition to a low carbon future. This means that, suddenly, there will by hydrogen pressure equipment in a lot of process areas where it wasn’t before, as fuel gas.

Hydrogen presents an interesting challenge for hazard analysis as it is lighter than air, rising and accumulating in places a more standard analysis would neglect. In my experience, the typical release modelling tools are for neutrally buoyant or negatively buoyant (heavier than air) gas releases, such as Gaussian plume models or dense gas models like SLAB, DEGADIS, and PHAST. They are not designed for, and may not accurately capture, the dispersion of hydrogen.

Dense gas models typically assume cloud dynamics that are particular to denser than air clouds, with limiting behavior that brings the results in line with a neutrally buoyant release. Denser than air clouds pile up around the source, leading to dispersion upwind of the source, and have sharper cloud fronts than a more neutral cloud. These features are often written into the governing equations for plume dispersion from the outset.

Neutral and positive buoyancy plume models typically account for buoyancy differences only through temperature as they are generally intended for hot stack gases and not low molecular weight gases. For example, the standard implementation of Brigg’s plume-rise in tools like ISC3 use only the temperature of the source to calculate the buoyant flux – implicitly assuming the molar weight of the gas is similar to that of air. The original Ooms model[^1] for positively buoyant plumes also only accounts for buoyancy differences due to temperature. These models would erroneously conclude that a stream of cold hydrogen gas would be heavier than air and would thus sink.

This leaves a lot of room for integral plume models that better handle the behaviour of low molecular weight gases. One such model is incorporated into [HyRAM+](https://energy.sandia.gov/programs/sustainable-transportation/hydrogen/hydrogen-safety-codes-and-standards/hyram/), from Sandia National Laboratories in the United States.[^2] It includes an integral plume model for positively buoyant plumes that accounts for differences in buoyancy by molar weight in addition to temperature, and was designed with hydrogen dispersion in mind.

HyRAM+ is implemented in python, with a Windows GUI, though I will be using it directly in a jupyter notebook. Partly because I use linux at home, but also I am interested in how one would use the plume dispersion and other tools independently. I’m interested in the use case where this is integrated into an existing process safety management system and what is needed are specific values from a consequence analysis such as the explosive mass.

## The Scenario

Just for something to play around with, consider the case of a leak from a hydrogen cylinder into the ambient air. Suppose a cylinder containing 50kg of hydrogen at 35MPa has fallen over and the valve has broken, creating a leak from a 1/4 in. hole at essentially ground level and is oriented at 45° upwards. The hydrogen is initially at ambient temperature and the ambient air is at standard conditions and is otherwise quiescent.

![](index_files/figure-html/ebac05ea-0df1-4764-b815-386f44a1c0eb-1-c367c681-01ca-4ac5-8c70-69cffef33ac3.png)

Figure 1: A sketch of the scenario: a hydrogen gas release from a fallen cylinder.

Using the HyRAM+ API we can create the ambient air, `air`, and hydrogen, `h2`, fluid models at initial conditions.

``` python
import numpy as np
import hyram.phys.api as api
import hyram.phys as hp
```

``` python
Ta, Pa = 288.15, 101325
air = api.create_fluid("Air", Ta, Pa)

Th2, Ph2 = Ta, 35e6
h2 = api.create_fluid("Hydrogen", Th2, Ph2)
```

The broken valve is initialized as an `Orifice` object, which has a diameter and a discharge coefficient. In this case I assume the discharge coefficient is 0.6.

``` python
d_H = 25.4e-3/4 # mm
c_d = 0.6 # assumed
theta = np.pi/4
orifice = hp.Orifice(d_H, c_d)
```

### Modeling the Jet

The jet is modeled, by HyRAM+, as as a steady-state jet consisting of 3 distinct zones:[^3]

1.  **Orifice flow** in which the release occurs *isentropically* through an orifice. HyRAM+ uses the [CoolProp](http://www.coolprop.org/) library to perform this calculation for the real fluid (unlike many other models which assume an ideal gas for simplicity). For most situations, such as with this example, the flow will be choked and the jet will enter the atmosphere at sonic velocity (Ma = 1) and under-expanded (i.e. the pressure in the jet is above atmospheric)
2.  **Notional nozzle** the under-expanded jet then expands to ambient pressure. HyRAM+ models this as occuring adiabatically and with no entrainment of ambient air. The expansion occurs across what is termed a *notional nozzle* as it is modeled as a nozzle stepping down the jet to ambient pressure, assuming isentropic expansion. The *notional nozzle* is assumed to be of negligible size, so this step is really about calculating the initial conditions for the actual dispersion.
3.  **Gaussian jet** at the end of the *notional nozzle*, and assuming that no cryogenic effects need to be corrected for, the jet is assumed to follow a self-similar Gaussian profile in both velocity and concentration. It is the same Gaussian model [I discussed](../../posts/turbulent_jet_notes/) [previously](../../posts/turbulent_jet_notes_part_2/) for a turbulent jet, however in that case the jet center-line was simply a straight line. In this case the center-line follows a curve through space which needs to be solved for. This is done using an integral plume model not unlike the Ooms model[^4] which accounts for entrainment, conservation of momentum, and conservation of mass.

The jet is created by initializing a `Jet` object, which solves the zones and integrates the governing equations to determine the plume center-line.

HyRAM+ has several internal models for solving the *notional nozzle*, the default is the model by Yüceil and Ötügen and is selected with the keyword parameters `nn_conserve_momentum=True` and `nn_T='solve_energy'`

``` python
jet = hp.Jet(h2, orifice, air, theta0=theta,
             nn_conserve_momentum=True,
             nn_T='solve_energy',
             verbose=True)
```

    solving for orifice flow... done
    solving for notional nozzle... done.
    integrating... done.

With this done, we can retrieve the mass flow-rate (in kg/s)

``` python
jet.mass_flow_rate
```

    0.4024272255826383

We can compare this to a simple ideal gas model of an adiabatic orifice[^5]

$$\dot{m} = c_d A_h \sqrt{ \rho_1 p_1 k \left( 2 \over k+1 \right)^{k+1 \over k-1} }$$

``` python
A_h = (np.pi/4)*d_H**2
k = 1.41

ideal_gas_jet = c_d*A_h*np.sqrt( h2.rho*h2.P*k*pow(2/(k+1),(k+1)/(k-1)) )

ideal_gas_jet
```

    0.37797876222402915

``` python
jet.mass_flow_rate/ideal_gas_jet
```

    1.0646821086315916

The HyRAM+ model is estimating a ~6% greater mass flow rate through the orifice than a simple ideal gas jet model. From an end user perspective, this adds a dimension of realism to the model without requiring really anything more from the user. There are probably several opportunities to use more realistic fluid models, elsewhere in the standard literature of hazard analysis, that haven’t been realized more for reasons of tradition and laziness than anything else.

In the past, modelling an isentropic nozzle with a real gas from scratch was a pain as there is a lot of overhead in implementing a more realistic equation of state. Especially gathering all of the relevant model parameters. With libraries like `CoolProp`, it really drops the barrier for incorporating more realistic fluid models into ones calculations.

### Calculating Downstream Distances

For hydrogen, the hazard we are most concerned with is fires and explosions. Conveniently, we can retrieve the lower flammability limit (LFL) for hydrogen without needing to look it up ourselves.

``` python
lfl = hp.FuelProperties(h2.species).LFL
```

and calculate the distance, along the plume center-line, to the LFL

``` python
streamline_dists = jet.get_streamline_distances_to_mole_fractions([lfl])

streamline_dists[0]
```

    19.655324152591245

similarly we can retrieve the x-y coordinates of the plume extent, out to the LFL

``` python
mole_frac_dists = jet.get_xy_distances_to_mole_fractions([lfl])

mole_frac_dists
```

    {0.04: [(0, 13.734800620965242), (0, 14.201255169630102)]}

![](index_files/figure-html/cell-11-output-2.png)

and, finally, calculate the flammable mass in the steady-state jet.

``` python
jet.m_flammable()
```

    0.2789535809847125

### Plotting the Plume Dispersion

The next obvious thing we want to do is plot the actual plume dispersion, to do this we retrieve the x-y coordinates and corresponding mass fraction (X), mole fraction (Y), velocity (v) and temperature (T) fields.

``` python
x, y, X, Y, v, T = jet._contourdata
```

we can use matplotlib to plot the concentrations and highlight the contour corresponding to the LFL

![](index_files/figure-html/cell-15-output-1.png)

### Doing it the Easy Way

Above I walked through the steps using the physics models included in HyRAM+, but if what you want is just the final plot and some basic parameters for QRA there is a much easier way: use the `analyze_plume_jet` model in the HyRAM+ API.

``` python
plume = api.analyze_jet_plume(air, h2, 
                              orif_diam=d_H,
                              rel_angle=theta,
                              dis_coeff=c_d,
                              nozzle_model='yuce',
                              contours=lfl,
                              xmin=0.0,
                              xmax=60,
                              ymin=0.0,
                              ymax=75,
                              vmin=0,
                              vmax=2*lfl,
                              output_dir='figures',
                              filename='h2_plume_fig.png')
```

![](index_files/figure-html/f1247962-7b07-4929-bc8d-be7dffbbee64-1-9785d155-d308-4c3c-96eb-ee3412136f7f.png)

By default this outputs a file, instead of plotting directly into the notebook, and does not allow for as much control of the final figure. But it returns the necessary arrays if you wanted to do your own thing.

The mass flow-rate, distance along the streamline to the LFL, and contour of the LFL are also retrievable.

``` python
plume['mass_flow_rate']
```

    0.4024272255826383

``` python
plume['streamline_dists'][0]
```

    19.655324152591245

``` python
plume['mole_frac_dists']
```

    {0.04: [(0, 13.734800620965242), (0, 14.201255169630102)]}

This does not return a `Jet` object, it returns a `Dict` with just the contours of the plume and some distances, so I am not entirely sure how one would get the explosive mass. This isn’t obviously exposed through the API either.

### Limitations

An important limitation, from a usability standpoint, is that there is no obvious way to retrieve the concentration for a given point. Suppose you have some coordinates *x*, *y*, *z* and you really need to know what the hydrogen concentration will be at that location *specifically*. HyRAM+ is not really set up to answer that question, or at least that functionality is not obviously exposed to the user. You could take the arrays of *x* and *y* points used for generating the plots, do a 2D-interpolation, and work it out from there, but that is kind of clunky.

Another limitation of this model, if it is being used for process equipment outdoors, is that there is no accounting for wind. Ambient conditions are always assumed to be quiescent. This leads to less dispersion than you would expect were wind included, and may over-estimate the degree to which the plume will rise and disperse vertically.

Another, more major limitation, is that there is no accounting for the ground. For large releases, near ground level, it may not be obvious that mass is being lost through the ground, and not accumulating as you would actually expect. For example, taking the above scenario and setting the release angle to 45° *downward*, the jet simply disappears into the earth. In reality the hydrogen should accumulate along the ground, or reflect off with some momentum. Releases near ground-level, with shallow release angles relative to horizontal, may have hazardous build-ups in areas, and that is being neglected by this model.

``` python
plume = api.analyze_jet_plume(air, h2, 
                              orif_diam=d_H,
                              rel_angle=-theta,
                              dis_coeff=c_d,
                              nozzle_model='yuce',
                              contours=lfl,
                              xmin=0,
                              xmax=60,
                              ymin=-65,
                              ymax=10,
                              vmin=0,
                              vmax=2*lfl,
                              output_dir='figures',
                              filename='h2_downward_plume_fig.png')
```

![](index_files/figure-html/7cf751fd-8561-4fa2-b93f-909fb90a3fa7-1-8572b75f-1e38-4394-bd2a-c2c2fd005e31.png)

For integral plume dispersion models, like this one, it is typical to restrict the plume center-line such that it cannot extend below the ground, i.e. any integration step that would have a center-line with *y\<0* is rejected and replaced with one with *y≥0*. It is also common to implement *ground reflection* where the plume dispersion “bounces off” the ground, perfectly elastically.

Preventing the plume from passing through the ground is strictly necessary for denser than air models, for example DEGADIS, as the plume naturally falls to ground level and rolls along it. That perhaps explains why HyRAM+ doesn’t implement this, the plume will naturally rise away from the ground due to the relative density of hydrogen. However, since HyRAM+ assumes the plume is *on the ground* by default, this strikes me as a significant trap for users. Shallow release angles will have non-physical results in the immediate vicinity of the jet.

## Indoor Accumulation

An important feature of this tool is that it allows one to easily model the accumulation of a buoyant layer along the ceiling in an enclosed space. Suppose, to continue the example, this happened in my workroom, which for the sake of simplicity is just a 4m × 4m room with 2.7m (9ft) ceiling. While the explosive mass in the steady state plume is pretty small, the lfl extent of the unconfined plume extends much further than the walls of my room. The hydrogen will hit the far wall and accumulate quite significantly.

![](index_files/figure-html/1432e82b-86b5-4efd-ac8a-a85c98cc47ea-1-510fa069-d010-4160-bbc1-6fb345669aca.png)

Figure 2: A sketch of the room, the cylinder is supposed to have fallen by one wall. A layer of hydrogen gas accumulates at the ceiling, with the boundary moving downward as more hydrogen accumulates.

### Cylinder Blowdown

The blowdown of the hydrogen cylinder will take some time and the exact blowdown curve is necessary for determining how rapidly the hydrogen will accumulate in the room. Assuming the jet it at the initial steady state mass-rate throughout will be very conservative and the entire contents of the cylinder will be gone within a few seconds.

HyRAM+ uses the governing equations for adiabatic blow-down.

$$\frac{dm}{dt} = -c_d A \rho v$$

$$\frac{du}{dt} = \frac{1}{m} \frac{dm}{dt} \left( h - u \right)$$

where *m* is the mass remaining in the tank, *u* is the specific internal energy, *h* the specific enthalpy, and *v* the velocity through an isentropic nozzle. The thermodynamic state variables (P, T) are recovered from the fluid model and the internal energy, *u*, and the density *ρ = m/V*.

First the cylinder is defined as a `Source` with an initial mass of hydrogen.

``` python
m_h2 = 50 #kg
cylinder = hp.Source.fromMass(m_h2,h2)
```

Then the cylinder can be blown down through the `orifice` previously defined. This numerically integrates the governing equations and returns the mass, pressure, temperature, and flowrate as functions of time.

A convenience function can also plot them for us.

``` python
cylinder.empty(orifice)

cylinder.plot_time_to_empty()
```

![](index_files/figure-html/736ae8c3-5c97-4879-a0ef-8704ba348679-1-d475e27c-27c4-465d-99fa-196684c1f7da.png)

### The Indoor Release

At this point the release is still unconfined. We need to define the room. This also includes defining the location of vents. Since no room is perfectly leak free, and for the sake of an example, I assume a similar leak area for a vent near the ceiling and one near the floor. I also define the cylinder as leaking from ground level essentially at one wall and aimed 45° upwards towards the opposite wall.

``` python
ceiling_height = 2.7 #m
floor_area = 16 #m^2
release_height = 0 #m

ceiling_vent = hp.Vent(A_h,2.6)
floor_vent = hp.Vent(A_h,0.01)

room = hp.Enclosure(ceiling_height, floor_area, release_height, ceiling_vent, floor_vent, Xwall=4)
```

The release model then estimates the accumulation of a flammable layer starting at the roof and extending downwards.

``` python
release = hp.IndoorRelease(source=cylinder,
                           orifice=orifice,
                           ambient=air,
                           enclosure=room,
                           theta0=theta,
                           nn_conserve_momentum=True,
                           nn_T='solve_energy',
                           tmax=30,
                           verbose=False)

release.plot_mass()
```

![](index_files/figure-html/354a8335-47cc-4ec1-9bac-9a5dfac1fd3d-1-8d17f0e0-4f8b-40a8-b7ba-d3a87a6254be.png)

At this point I thought, initially, that there was something wrong with the code. Why does the flammable mass suddenly disappear? Where does it go? Nowhere. HyRAM+ by default assumes the flammable mass is between the LFL and UFL. At around 15 seconds the room is essentially saturated with hydrogen and above the UFL, hence why it suddenly disappears. This can be seen by plotting the flammable layer at the ceiling.

``` python
release.plot_layer()
```

![](index_files/figure-html/fc183c69-0a00-4c32-9388-2fda4fb7397e-1-95027319-589e-4d19-88ff-d62295e0357a.png)

By 15 seconds the layer reaches the floor and the entire room is above the UFL. Some recommend not cutting off at the UFL, this room is still quite hazardous, say if someone opened a door there would be an explosive mixture right in the door-frame that could explode and that explosion would mix with the rest of the gas and the whole mass of released hydrogen could explode.

To consider the flammable mass to be the mixed area above the LFL and include areas that exceed the UFL, the `X_lean` and `X_rich` keyword arguments must be used.

``` python
full_release = hp.IndoorRelease(source=cylinder,
                                orifice=orifice,
                                ambient=air,
                                enclosure=room,
                                theta0=theta,        
                                X_lean=lfl,
                                X_rich=1.0,
                                nn_conserve_momentum=True,
                                nn_T='solve_energy',
                                tmax=30,
                                verbose=False)

full_release.plot_mass()
```

![](index_files/figure-html/655a46be-7861-4c44-b9b3-dd7c869ac67a-1-c098687a-837e-48f0-ae23-9cd5fbaf9500.png)

### Using the HyRAM+ API

This whole analysis can also be accomplished using the API and the `analyze_accumulation` function. It outputs a series of plots into a given folder, including calculating the jet trajectories for a series of user selected times.

``` python
api.analyze_accumulation(amb_fluid=air,
                         rel_fluid=h2,
                         tank_volume=cylinder.V, 
                         orif_diam=d_H, 
                         rel_height=release_height,
                         enclos_height=ceiling_height, 
                         floor_ceil_area=floor_area,
                         ceil_vent_xarea=A_h, 
                         ceil_vent_height=2.6,
                         floor_vent_xarea=A_h, 
                         floor_vent_height=0.01,
                         dist_rel_to_wall=4.0,
                         tmax=30,
                         times=[1,5,15,20,25,30],
                         orif_dis_coeff=c_d,
                         rel_angle=theta,
                         nozzle_key='yuce',
                         output_dir="figures/accumulation")
```

    {'status': 1,
     'pressures_per_time': array([ 388375.73527918, 3092893.44785494,       0.        ,
                  0.        ,       0.        ,       0.        ]),
     'depths': array([1.34306015, 2.41226448, 2.45803334, 2.45809352, 2.4631503 ,
            2.46359848]),
     'concentrations': array([18.58049761, 43.85233797, 81.37521187, 89.24254417, 93.32644083,
            95.79735125]),
     'overpressure': 8136855.548411997,
     'time_of_overp': 11.970055170861283,
     'mass_flow_rates': array([0.3978773 , 0.38039983, 0.3417355 , 0.32307435, 0.30734882,
            0.29251744]),
     'pres_plot_filepath': 'figures/accumulation/pressure_plot_20240921-132132.png',
     'mass_plot_filepath': 'figures/accumulation/flam_mass_plot_20240921-132132.png',
     'layer_plot_filepath': 'figures/accumulation/layer_plot_20240921-132132.png',
     'trajectory_plot_filepath': 'figures/accumulation/trajectory_plot_20240921-132132.png',
     'mass_flow_plot_filepath': 'figures/accumulation/time-to-empty_20240921-132132.png'}

![](index_files/figure-html/0d0d55db-5c7f-4dbb-b894-fb20aeaa5893-5-f293a0a3-4d98-4b13-b221-8a8b6a56c3ef.png)

![](index_files/figure-html/0d0d55db-5c7f-4dbb-b894-fb20aeaa5893-1-3a9e9b1f-08d6-4597-8282-d0568c3ecf51.png)

![](index_files/figure-html/0d0d55db-5c7f-4dbb-b894-fb20aeaa5893-2-72d94995-43ae-446b-9b94-d8687b1798de.png)

![](index_files/figure-html/0d0d55db-5c7f-4dbb-b894-fb20aeaa5893-3-afea3acc-bbf3-441e-8039-eb35b50d9f3b.png)

![](index_files/figure-html/0d0d55db-5c7f-4dbb-b894-fb20aeaa5893-4-bd38e109-3f1c-45e4-ae91-f53944d14238.png)

### Limitations

One limitation that stuck out to me, in the blowdown model, is that the blowdown is either at a constant heat flux or adiabatic (which is constant at zero). Blowdown models where the vessel is isothermal are fairly typical, especially for large (un-insulated) vessels blowing down through a small valve. For small vessels, assuming an adiabatic blowdown is reasonable, but this limits the model as the vessels get larger.

## Final Thoughts

If you are looking for a quick and easy-to-use tool for performing hazard analysis of hydrogen releases, [HyRAM+](https://energy.sandia.gov/programs/sustainable-transportation/hydrogen/hydrogen-safety-codes-and-standards/hyram/) is worth checking out. I haven’t gone into it here, but the tool allows you to continue the analysis into blast over-pressure and a much more fully featured QRA. They python library allows you to split out each piece of the model, allowing you to really explore what it is doing, but also making it easier to pull out relevant pieces for comparison to other hazard analysis tools one might be using in a plant setting.

The indoor accumulation model is worth exploring, for sites that are transitioning to hydrogen, as most “screening level” indoor accumulation models I have seen consider either a heavier-than-air layer along the ground or the entire indoor space (or zone, if it divides the area into zones) having one, fully-mixed, concentration. So it is possible that the standard plant tools for, e.g., LOPA may have blind spots for the unique hazards that hydrogen can present (e.g. accumulating as a flammable layer along the ceiling).

For chemical plants that also operate a cogen, they may already have hydrogen venting into the air in an indoor space: large turbines (\>60MW) typically use hydrogen coolant. It might be worthwhile running a HyRAM+ model for that venting just to confirm that the small quantities vented into the turbine hall are not an issue. While this may be a well known and well understood aspect of turbine operations, for people in the power business, process safety engineers tend to gasp and clutch their chests when told of routine venting of flammable and explosive gases into enclosed spaces.

## References

AIChE/CCPS. *Guidelines for Consequence Analysis of Chemical Releases.* New York: American Institute of Chemical Engineers, 1999.

Ehrhart, Brian D., Ethan S. Hecht, and Benjamin B. Schroeder. *Hydrogen Plus Other Alternative Fuels Risk Assessment Models (HyRAM+) Version 5.1 Technical Reference Manual*, 2023. <https://doi.org/10.2172/2369637>.

Ehrhart, Brian D., Cianan Sims, Ethan S. Hecht, Benjamin B. Schroeder, Benjamin R. Liu, Katrina M. Groth, John T. Reynolds, and Gregory W. Walkup. “HyRAM+ (Hydrogen Plus Other Alternative Fuels Risk Assessment Models).” Sandia National Laboratories, February 8, 2024. <https://hyram.sandia.gov>.

Ooms, G. “A New Method for the Calculation of the Plume Path of Gases Emitted by a Stack.” *Atmospheric Environment (1967)* 6, no. 12 (1972): 899–909. <https://doi.org/10.1016/0004-6981(72)90098-4>.

## Credits

- Banner: Daniil Prikhno ( [Pexels](https://www.pexels.com/photo/teal-gas-tanks-11489637/) )

[^1]: [Ooms, “A New Method for the Calculation of the Plume Path of Gases Emitted by a Stack”](#ref-ooms-1972).

[^2]: [Ehrhart et al., “HyRAM+ (Hydrogen Plus Other Alternative Fuels Risk Assessment Models)”](#ref-erhart-2024).

[^3]: [Ehrhart, Hecht, and Schroeder, *Hydrogen Plus Other Alternative Fuels Risk Assessment Models (HyRAM+) Version 5.1 Technical Reference Manual*](#ref-erhart-2023).

[^4]: [Ooms, “A New Method for the Calculation of the Plume Path of Gases Emitted by a Stack”](#ref-ooms-1972).

[^5]: [AIChE/CCPS, *Guidelines for Consequence Analysis of Chemical Releases.*](#ref-ccps-1999)
