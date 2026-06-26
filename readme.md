Special thanks to @meritzio for porting the `humidityRhoThermo` library to v13.

# Important for this version v13 (ported by @meritzio)
_original text from Samuel Meritzio (see PR comments)_

The version-9 code has been incrementally modified to compile for each subsequent major version (10, 11, 12, 13), following the required refactoring of OpenFOAM library in order for it to compile. Testing was not carried out on versions 10-12 and I do not intend to, as the purpose was to modernise for OpenFOAM-13.

As per the original application - there is no experimental verification & validation of the code. The extent of validation is that simulation of the tutorial cases has been carried out to ensure that there are little to no differences in result between v9 and v13.

The example below shows that with a PIMPLE-RAS study, no difference in the final temporal profile for scalar and vector fields was observed.

<img width="1561" height="772" alt="image" src="https://github.com/user-attachments/assets/af301d07-7610-49b4-80c8-87e95d37030b" />

Differences in final residuals and execution and clock time were observed to a minor degree and can be explained by the changes made to the underlying OpenFOAM solver implementations with subsequent versions.

Further info
buoyantHumidityPimpleFoam and buoyantHumiditySimpleFoam now work under a single application buoyantHumidityFoam. SIMPLE or PIMPLE is now used by this single application depending on whether the discretization time scheme is defined as steadyState or otherwise (Euler, Crank-Nicolson etc). This was carried to align with the new modular focus of OpenFOAM.

Scalar fields thermo:relHum and thermo:specificHumidity have been renamed to relHum and specificHumidity respectively, as this prevents some minor issues with post processing into file formats such as ensight, and allowing remote file transfer without the colon in the field names causing issues.



# Thermodynamic library: humidityRhoThermo
This library takes humidity effects into account and is mainly built for HVAC analysis. The validity is limited to around 1 bar and -50 degC to 100 degC. The library is built for different OpenFOAM versions. For more complex analysis (different pressure than atmospheric one or higher temperatures) one should use the reactingFoam for taking into account the humidity.

# How to use it

Clone the repository to any place you want using the following command:
```console
@-: git clone https://github.com/shor-ty/humidityRhoThermo.git
```

After that load your OpenFOAM environment (if not already happend) and move into the repository. Here checkout your version you want:
```console
@~: git checkout <TAB><TAB>
OpenFOAM-6.x
OpenFOAM-7.x
OpenFOAM-v8
OpenFOAM-v9
OpenFOAM-v10
OpenFOAM-v11
OpenFOAM-v12
OpenFOAM-v13
OpenFOAM-v1712
OpenFOAM-v1806
OpenFOAM-v1812
OpenFOAM-v1906
OpenFOAM-v1912
OpenFOAM-v2012
OpenFOAM-v2112
@~: git checkout OpenFOAM-v9
```
After you switched to your OpenFOAM version, you have to compile the library first and after that the solver:
```console
@~: cd src/thermodynamic/basic/
@~: wmake libso
@~: cd ../../../applications/solvers/heatTransfer/buoyantHumidityPimpleFoam/
@~: wmake
```
You are done. After that you can use the buoyantHumidityPimpleFoam solver.

# Sponsored
This project was sponsered by Tian Building Engineering

# Rebuilt
This version was initially created by Tobias Holzmann for OpenFOAM-v9 but needed to be changed and modified as the Foundation version was changed in addition.
The rebuilt for the latest OpenFOAM-v9 version was done by Dr. Robert Castilla. Thanks for that.
