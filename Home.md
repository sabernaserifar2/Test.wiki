# Polarizable Charge Equilibration Model
Electrostatic interactions play a critical role in determining the properties, structures, and dynamics of chemical, biochemical, and material systems. These interactions are described well at the level of quantum mechanics (QM) but not so well for the various models used in force field simulations of these systems. **Polarizable Charge Equilibration (PQEq)** model has been developed to predict rapidly and dynamically the atomic charges and polarization underlying the electrostatic interactions. The parameters for PQEq are derived from experimental atomic properties of all elements up to Nobelium (atomic no. =102). 
## 1. Overview of the model
The polarization is described using an atomic sized Gaussian shaped electron density that can polarize away from the core in response to internal and external electric fields, while at the same time adjusting the charge on each core (also described as a Gaussian function) so as to achieve a constant chemical potential across all atoms of the system. A schematic of the PQEq model for a two atom system is shown below (Fig. 1). Defining the total charge (core plus shell) on _i_-th atom as _q<sub>i</sub>_, the individual charges on the core and shell are _q<sub>ic</sub> = q<sub>i</sub> + Z<sub>i</sub>_ and _q<sub>is</sub> = -Z<sub>i</sub>_, respectively. 
<img src="http://i64.tinypic.com/2eog0oj.jpg" border="0" alt="Image and video hosting by TinyPic">

_Fig 1. Partition of a two-atom system into core and shell for the PQEq model. Both cores and shells are described by spherical _1s_ Gaussian charge distributions. The core (_ρ<sub>ic</sub>_) consists of two parts; _ρ<sub>i</sub>_ with a variable total charge (_q<sub>i</sub>_) and _ρ<sub>iZ</sub>_ with a fixed total charge (_Z<sub>i</sub>_). The shell (_ρ<sub>is</sub>_) has a fixed total charge of _-Z<sub>i</sub>_. The shell and core of an atom interact with each other through a harmonic spring force. Cores and shells of different atoms interact with each other through Coulombic interactions as well. The atomic charge on each core (_q<sub>i</sub>_) is allowed flow within the system until the atomic chemical potentials are equalized._


The Coulombic energy is expressed as

<img src="http://i66.tinypic.com/2yjrdp1.jpg" border="0" alt="Image and video hosting by TinyPic">

where _i_ and _j_ are atomic indices. _K<sub>s</sub>_ is spring force constant, &#967;<sub>i</sub>_ is the Mulliken electronegativity and _J<sup>0</sup><sub>ii</sub>_ is the idempotential (hardness) or electron capacity of the _i_-th atom. The second sum is the pairwise shielded Coulomb interaction energy between all cores and shells. The _T(r)_ is a 7th order taper function. The _C(r)_ function is electrostatic energy between two Gaussian charges given by

<a href="http://tinypic.com?ref=2csceh5" target="_blank"><img src="http://i65.tinypic.com/2csceh5.jpg" border="0" alt="Image and video hosting by TinyPic"></a>

where the width of the distribution given by _&#945;<sub>ik</sub>_ = _&#955;_/_R<sub>ik</sub><sup>2</sup>_. Here, _R<sub>ik</sub>_ is the covalent atomic radius and _&#955;_ is a parameter that converts the overlap of two Gaussian charges to an effective shielding. 

## 2. Compiling the Code
The PQEq code has been developed as a [package](http://lammps.sandia.gov/doc/Section_packages.html) for [LAMMPS](http://lammps.sandia.gov/) molecular dynamics simulator. 
To install PQEq, simply run the following command while you are in the src directory: 
 
`make foo`

where foo is a a low-level Makefile that you need to create for your machine (Makefile.foo) and leave a copy of it in the src/MAKE directory. LAMMPS provides several Makefile examples in the src/MAKE directory that can be easily modified based on your machine. Consult [Making LAMMPS](http://lammps.sandia.gov/doc/Section_start.html#start-2) and [Making LAMMPS with optional packages](http://lammps.sandia.gov/doc/Section_start.html#start-3) for more information.


## 3. Running PQEq
To run PQEq, the user should provide at least two files: 
1. Input file: contains the [LAMMPS commands](http://lammps.sandia.gov/doc/Section_commands.html) to run a simulation
2. Data file: contains information about the size of the problem, initial core and shell coordinates, molecular topology, and (optionally) PQEq parameters.   

### 3.1. Input file
The following commands should be added to the [LAMMPS input](http://lammps.sandia.gov/doc/Section_commands.html) file:

`units real` 

`atom_style pqeq`

`pair_style coul/pqeqgauss cutoff1 cutoff2`

`fix ID group-ID pqeq Nevery cutoff1 cutoff2 tolerance`

* cutoff1,cutoff2 = lower and upper cutoff for 7th order Taper function 
* ID = user-assigned name for the [fix](http://lammps.sandia.gov/doc/fix.html)
* group-ID = ID of the group of atoms to apply the fix to
* Nevery = perform PQEq charge and shell equlibriation every this many steps
* tolerance = precision to which charges will be equilibrated

#### Example
`pair_style coul/pqeqgauss 0.0 12.0`

`fix pqeq all pqeq 1 0.0 12.0 1.0e-6`

#### Description 
The [_units_](http://lammps.sandia.gov/doc/units.html) command sets all quantities specified in the input script and data file to [real units](http://lammps.sandia.gov/doc/units.html) which is required by PQEq. The [_atom_style_](http://lammps.sandia.gov/doc/atom_style.html) commands defines the style of atoms and determines what attributes are associated with the atoms. The [_pair_style_](http://lammps.sandia.gov/doc/pair_style.html) command computes the electrostatic potential energy, atomic forces, and virials based on the PQEq potential (see above eqaution). The [_fix_](http://lammps.sandia.gov/doc/fix.html) updates the atomic charges and shell positions each _Nevery_ time steps. 
The parameters of PQEq could be either defined in the input file (right after the _pair_style_ command):

`pair_coeff I I Xi Ji Rc polar Z Rs Ks K4`

or in the data file (see next section):

`Pair Coeffs`

`I Xi Ji Rc polar Z Rs Ks K4`


* I= atom type (Note: don't need to define cross terms)
* Xi= electronegativity 
* Ji= idempotential 
* Rc= the core radius 
* polar= 1: polarizable and 0: nonpolarizable atom 
* Z= the amount of fixed charge on core and shell
* Rs= the shell radius 
* Ks= spring force constant for 2nd order term 
* K4= spring force constant for 4th order term (not used currently!) 

### 3.2. Data file

The data file for PQEq is defined in the same way that LAMMPS defines [data files](http://lammps.sandia.gov/doc/read_data.html). But, for the _pqeq_ atom style the [_Atom_](http://lammps.sandia.gov/doc/read_data.html) section has the following format: 

atom-ID molecule-ID atom-type q x y z sx sy sz 

where sx,sy,sz are the relative positions of the shell of atom _i_ with respect to the core of the atom _i_.

## 4. Coupling PQEq with other Potentials

Our implementation allows hybrid combination of PQEq with other available potentials in LAMMPS (e.g. ReaxFF, UFF, Dreiding, CHARMM, and COMPASS) to account for the electrostatic part of the interactions. It is done via the LAMMPS [hybrid and hybrid/overlay styles](http://lammps.sandia.gov/doc/pair_hybrid.html) commands.     
 
## 5. Examples

The example directory contains several examples for running simulations with PQEq. The examples/01-PlainPQEq provides an example of how to run PQEq charge and shell calculations for the ice crystal. The example/02-PQEq_ReaxFF directory contains an example of coupling PQEq with ReaxFF force field for reactive simulation of RDX system. 

The following command can be used to run each example:

`lmp_foo < lammps.in`

where _lmp_foo_ is the LAMMPS executable binary and _lammps.in_ is the LAMMPS input control file (see above). It is also possible to run PQEq using several processors. 

## 6. Developers

**Saber Naserifar** and **William A. Goddard III**, _[Materials and Process Simulation Center](http://www.wag.caltech.edu/), California Institute of Technology, Pasadena, California 91125, USA_ 


## 7. License


## 8. Reference 
S. Naserifar, D. J. Brooks, W. A. Goddard III, and V. Cvicek. Polarizable charge equilibration model for predicting accurate electrostatic interactions in molecules and solids. _J. Chem. Phys._ **146**, 124117 (2017)