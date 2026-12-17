help([[
This module loads libraries for MPAS-Model on Gaea C6 using spack-stack 2.1.1
]])

whatis([===[Loads libraries for MPAS-Model on Gaea C6 using spack--stack 2.1.1 ]===])
prepend_path("MODULEPATH", "/ncrc/proj/epic/spack-stack/c6/spack-stack-2.1.1/envs/ue-oneapi-2025.2.1/modules/Core")

load("stack-intel-oneapi-compilers/2025.2.1")
load("stack-cray-mpich/8.1.32")
load("intel-oneapi-mkl/2025.2")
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

setenv("I_MPI_CC", "icx")
setenv("I_MPI_CXX", "icpx")
setenv("I_MPI_FC", "ifx")
setenv("CC","cc")
setenv("CXX","CC")
setenv("FC","ftn")
