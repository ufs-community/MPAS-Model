help([[
This module loads libraries for MPAS-Model on Hercules/Orion with spack-stack 2.1.1
]])

whatis([===[Loads libraries for MPAS-Model on Hercules/Orion with spack-stack 2.1.1 ]===])
prepend_path("MODULEPATH", "/apps/contrib/spack-stack/spack-stack-2.1.1/envs/ue-oneapi-2025.3.1/modules/Core")
prepend_path("MODULEPATH", "/apps/contrib/spack-stack/modulefiles")

load("stack-intel-oneapi-compilers/2025.3.1")
load("stack-intel-oneapi-mpi/2021.17")
load("intel-oneapi-mkl/2025.3.0")
load("cmake/3.31.8")
load("parallel-netcdf/1.12.3")
load("parallelio/2.6.2")

if mode() == "load" then
  setenv("PNETCDF", os.getenv("parallel_netcdf_ROOT"))
  setenv("NetCDF_C_ROOT", os.getenv("netcdf_c_ROOT"))
  setenv("NetCDF_FORTRAN_ROOT", os.getenv("netcdf_fortran_ROOT"))
  setenv("NETCDF_C_ROOT", os.getenv("netcdf_c_ROOT"))
  setenv("NETCDF_FORTRAN_ROOT", os.getenv("netcdf_fortran_ROOT"))
end
if mode() == "unload" then
  unsetenv("PNETCDF")
  unsetenv("NetCDF_C_ROOT")
  unsetenv("NetCDF_FORTRAN_ROOT")
  unsetenv("NETCDF_C_ROOT")
  unsetenv("NETCDF_FORTRAN_ROOT")
end

setenv("CMAKE_C_COMPILER", "mpiicx")
setenv("CMAKE_CXX_COMPILER", "mpiicpx")
setenv("CMAKE_Fortran_COMPILER", "mpiifx")
