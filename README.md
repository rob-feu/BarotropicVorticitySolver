## Barotropic vorticity equation solver

This project is about studying the barotropic vorticity equation (bve) and solving it using two different numerical methods: the finite difference method and the spectral method.
The bve gives rise to some interesting meteorological phenomenums. One of great importance is the Rossby waves.

The Barotropic approximation in the atmosphere states that the air density only depends on the pressure: $\rho=\rho(P)$. In this case, the isobaric surfaces are also isothermal surfaces so the geostrophic wind resulting from the balance between the horizontal pressure gradient and the coriolis force is constant with heigh. So this model is intrisically two dimensional.

## How to nstall the library


* Clone the repository
* Add the build folder (-DBUILD_TESTS=OFF if you don't want to build the tests files): 
```text
cmake -B build 
```
* Compile: 
```text
cmake --build build -j
```
* Install the library to make it available for include: 
```text
sudo cmake --install build
```

## The finite difference method

This method is implemented on a cartesian 2D rectangular grid in order to solve the bve on a $\beta$-plane.