Types of Input & Output Files
=============================

This section describes the basic file types used by the Tinker package. Let's say you wish to perform a calculation on a particular small organic molecule. Assume that the file name chosen for our input and output files is sample. Then all of the Tinker files will reside on the computer under the name sample.xxx where .xxx is any of the several extension types to be described below.

**SAMPLE.XYZ**

The .xyz file is the basic Tinker Cartesian coordinates file type. It contains a title line, and an optional line with lattice or periodic box information as three length and three angle values. This is followed by one line for each atom in the structure. Each atom line contains: the sequential number within the structure, an atomic symbol or name, X-, Y-, and Z-coordinates, the force field atom type number of the atom, and a list of the atoms connected to the current atom. Except for programs whose basic operation is in torsional space, all Tinker calculations begin from some version of an .xyz file format.

**SAMPLE.INT**

The .int file contains an internal coordinates representation of the molecular structure. It consists of a title line followed by one line for each atom in the structure. Each line contains: the sequential number within the structure, an atomic symbol or name, the force field atom type number of the atom, and internal coordinates in the usual Z-matrix format. For each atom the internal coordinates consist of a distance to some previously defined atom, and either two bond angles or a bond angle and a dihedral angle to previous atoms. The length, angle and dihedral definitions do not have to represent real bonded interactions. Following the last atom definition are two optional blank line separated sets of atom number pairs. The first list contains pairs of atoms that are covalently bonded, but whose bond length was not used as part of the atom definitions. These pairs are typically used to close ring structures. The second list contains bonds that are to be broken, i.e., pairs of atoms that are not covalently bonded, but which were used to define a distance in the atom definitions.

**SAMPLE.KEY**

The keyword parameter file generally has the extension .key and is optionally present during Tinker calculations. It contains values for any of a wide variety of switches and parameters that are used to change the course of the computation from the default. The detailed contents of this file is explained in a latter section of this User's Guide. If a molecular system specific keyfile, in this case sample.key, is not present, the the Tinker program will look in the same directory for a generic file named tinker.key.

**SAMPLE.DYN**

The .dyn file contains values needed to restart a molecular or stochastic dynamics computation. It stores the current position, current velocity and current and previous accelerations for each atom, as well as the size and shape of any periodic box or crystal unit cell. This information can be used to start a new dynamics run from the final state of a previous run. Upon startup, the dynamics programs always check for the presence of a .dyn file and make use of it whenever possible. The .dyn file is updated concurrent with the saving of a new dynamics trajectory snapshot.

**SAMPLE.END**

The .end file type provides a mechanism to gracefully stop a running Tinker calculation. At appropriate checkpoints during a calculation, Tinker will test for the presence of a sample.end file, and if found will terminate the calculation after updating the output. The .end file can be created at any time during a computation, and will be detected when the next checkpoint is reached. The file may be of zero size, and its contents are unimportant. In the current version of Tinker, the .end mechanism is only available within dynamics-based programs.

**SAMPLE.001, SAMPLE.002, ....**

Several types of computations produce files containing a three or more digit extension (.001 as shown; or .002, .137, .5678, etc.). These are referred to as cycle files, and are used to store various types of output structures. The cycle files from a given computation are identical in internal structure to either the .xyz or .int files described above. For example, the vibrational analysis program can save the tenth normal mode in sample.010. A molecular dynamics-based program might save its tenth 0.1 picosecond frame (or an energy minimizer its tenth partially minimized intermediate) in a file of the same name.

**SAMPLE.LOG**

The Force Field Explorer interface to Tinker saves results of all calculations launched from the GUI to a log file with the .log suffix. Any output that would normally be directed to the screen after starting a program from the command line is appended to this log file by Force Field Explorer.

**SAMPLE.ARC**

A Tinker archive file is simply a series of .xyz Cartesian coordinate files appended together one after another. This file can be used to condense the results from intermediate stages of an optimization, frames from a molecular dynamics trajectory, or set of normal mode vibrations into a single file for storage. The Tinker archive file can be displayed as a sequential frame "movie" by the Force Field Explorer modeling program.

**SAMPLE.CIF**

This file type contains coordinate information in the PDBx/mmCIF format developed by the RCSB Protein Data Bank for deposition of model structures based on macromolecular X-ray diffraction and NMR data. Although Tinker itself does not use .cif files directly for input/output, auxiliary programs are provided with the system for interconverting .cif files with the .xyz format described above.

**SAMPLE.DCD**

The Tinker DCD implementation is a binary trajectory archive file in the CHARMM/XPLOR DCD format as supported by VMD and other visualization packages. It contains a single header section with a title, the number of atoms, and other information. This is followed by a section for each trajectory frame containing the six lattice parameter values and X,Y,Z coordinates. No connectivity or atom type information is stored. The DCD file can be read by VMD along with a PDB file or Tinker XYZ file, and then displayed as a sequential frame "movie".

**SAMPLE.PDB**

This file type contains coordinate information in the legacy PDB format developed by the RCSB Protein Data Bank for deposition of model structures based on macromolecular X-ray diffraction and NMR data. Although Tinker itself does not use .pdb files directly for input/output, auxiliary programs are provided with the system for interconverting .pdb files with the .xyz format described above.

**SAMPLE.SEQ**

This file type contains the primary sequence of a biopolymer in the standard one-letter code with 50 residues per line. The .seq file for a biopolymer is generated automatically when a PDB file is converted to Tinker .xyz format or when using the PROTEIN or NUCLEIC programs to build a structure from sequence It is required for the reverse conversion of a Tinker file back to PDB format.

**SAMPLE.FRAC**

The fractional coordinates corresponding to the asymmetric unit of a crystal unit cell are stored in the .frac file. The internal format of this file is identical to the .xyz file; except that the coordinates are fractional instead of in Angstrom units.

**SAMPLE.MOL2**

File conversion to and from the Tripos Sybyl MOL2 file format is supported by Tinker. The utility programs XYZMOL2 and MOL2XYZ transform a Tinker XYZ file to MOL2 format, and the reverse.

**SAMPLE.FRC**

The .frc file contains the components of the force on the atoms. It consists of a title line followed by one line for each atom in the structure. Each line contains: the sequential number within the structure, an atomic symbol or name, X-, Y-, and Z-components of the force in units of kcal/mol/Ang, the force field atom type number of the atom, and a list of the atoms connected to the current atom. As controlled by keywords, this file type is optionally written during Tinker optimization or molecular dynamics calculations.

**SAMPLE.UIND**

The .uind file contains the components of the induced dipole vector on the atoms. It consists of a title line followed by one line for each atom in the structure. Each line contains: the sequential number within the structure, an atomic symbol or name, X-, Y-, and Z-components of the induced dipole in units of Debye, the force field atom type number of the atom, and a list of the atoms connected to the current atom. As controlled by keywords, this file type is optionally written during Tinker optimization or molecular dynamics calculations using polarizable force fields.

**SAMPLE.OST, SAMPLE.META, SAMPLE.ABF**

These files hold the bias history written by dynamics with LAMBDA-MODE OST, META or ABF, for orthogonal space tempering, metadynamics or the adaptive biasing force. Each begins with a fixed-size header naming the method, followed by the integer state (the step count, LAMBDA-INTERVAL, the lambda grid and the number of saved entries), for orthogonal space tempering and metadynamics a grid state (the bin widths, the gaussian cutoff and the temperature), and the state of the lambda particle; the header is rewritten in place as the run proceeds. One line is then appended for each deposited entry: for .ost the step, its packed lambda and dU/dlambda bin, the lambda and dU/dlambda centers, the height and the two gaussian widths; for .meta the step, the lambda center, the height and the width; and for .abf the step, the recorded lambda and the recorded dU/dlambda. The lambda and dU/dlambda of an .ost or .abf entry are those of the last step of its interval, or the interval averages with LAMBDA-RECORD AVERAGE; the file does not say which. Each orthogonal space tempering or metadynamics run starts a new version of its file, while an adaptive biasing force run continues an existing .abf history with the same LAMBDA-NBIN and LAMBDA-INTERVAL values. These files are analyzed with the ANALYZELMDA program.

**SAMPLE.TI**

The .ti file is written by dynamics with LAMBDA-MODE TI, for thermodynamic integration over a schedule of lambda windows. After the Tinker banner, a header gives the number of lambda windows, the steps per block average set by TI-NSTEPAVG, the equilibration ratio, the number of dynamics steps and the total number of block averages. Each following line holds one block average from the production portion of a window: its index, the window lambda, the mean dU/dlambda over the block and the standard deviation within the block. The file is analyzed with the ANALYZELMDA program.

**SAMPLE.FEP**

The .fep file is written by dynamics with LAMBDA-MODE FEP, for free energy perturbation over a schedule of lambda windows. After the Tinker banner, a header gives the number of lambda windows, the steps between samples set by LAMBDA-INTERVAL, the equilibration ratio, the number of dynamics steps, the total number of energy values, the simulation temperature and, for an isobaric simulation, the pressure. Each sample over the production portion of a window then adds one line at the window lambda followed by one line at the lambda of each neighboring window, holding the step, the simulation lambda, the trial lambda, the potential energy at the trial lambda and the box volume. The file is analyzed with the ANALYZELMDA program.

**SAMPLE.BIAS**

The .bias file is written by dynamics when TORSION-BIAS or TORTORS-BIAS terms are in use. After the Tinker banner, a header gives the simulation temperature, the steps between samples set by TORSION-BIAS-INTERVAL, the time step, the lambda sampling method and the equilibration ratio, followed by one line for each TORSION-BIAS term that matches a torsion, with its four atom classes, or its four atom numbers as negative values for a term given by atoms, and the amplitude and phase of each of its six Fourier terms, then one line for each TORTORS-BIAS term that matches a bitorsion, with its five atom classes or negative atom numbers, its grid size, the sum of its grid values and a hash of its grid angles and values. Each following line holds one sample: the step, the simulation time in picoseconds, the lambda value, the torsional bias energy and, for orthogonal space tempering, the g kernel bias at that lambda and dU/dlambda, which is zero for any other lambda sampling method. In a run over lambda windows only the production portion of each window is sampled. Each run starts a new version of the file, except that an orthogonal space tempering, metadynamics or adaptive biasing force run continuing a bias history with earlier steps appends to the latest .bias file, whose header settings, TORSION-BIAS and TORTORS-BIAS terms must match the run, with steps and times following its last sample, or the step count restored with the history when that is later; a final sample cut short by an interrupted run is removed first, while any other unreadable sample stops the run. The file is analyzed with the ANALYZELMDA program, which also writes a .bias file from the frames of an archive.

**SAMPLE.SERIES, SAMPLE.FREEENERGY, SAMPLE.GKERNEL, SAMPLE.BIASENERGY**

These files are written by the ANALYZELMDA program. The .series file lists the saved history of an orthogonal space tempering, metadynamics or adaptive biasing force run along with the free energy estimate after each entry, or the samples of a torsional .bias file along with the running bias correction of each lambda window or bin. The .freeenergy file gives the final free energy along with its profile over lambda for those methods, or the free energy of each lambda window and the totals over the schedule for free energy perturbation and thermodynamic integration. For all but metadynamics it also gives the number of blocks and trials of a block bootstrap with the resulting error, along with the number of trials left out for a bias history, and for a schedule of lambda windows the error found from the scatter between neighboring windows. The .gkernel file holds the orthogonal space tempering bias on its lambda and dU/dlambda grid. The .biasenergy file gives the correction that removes a torsional bias at each fixed lambda value of a .bias file, or in each lambda bin when lambda moves during the run, with its effective sample size and bootstrap error, and the change in the correction from the lowest to the highest lambda. Each analysis writes the next free version of these files, so earlier results are kept.

**PARAMETER FILES (*.PRM)**

The potential energy parameter files distributed with the Tinker package end in the extension .prm, although this is not required by the programs themselves. Each of these files contains a definition of the potential energy functional forms for that force field as well as values for individual energy parameters. For example, the mm3pro.prm file contains the energy parameters and definitions needed for a protein-specific version of the MM3 force field.
