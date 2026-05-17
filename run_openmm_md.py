from openmm.app import *
from openmm import *
from openmm.unit import *
from sys import stdout

pdb = PDBFile('Wildtype_1_D.pdb')

forcefield = ForceField('amber14-all.xml', 'amber14/tip3pfb.xml')
modeller = Modeller(pdb.topology, pdb.positions)

# Add missing hydrogens and solvate
modeller.addHydrogens(forcefield, pH=7.0)
modeller.addSolvent(
    forcefield,
    model='tip3p',
    padding=1.0 * nanometers,
    ionicStrength=0.15 * molar
)

system = forcefield.createSystem(
    modeller.topology,
    nonbondedMethod=PME,
    nonbondedCutoff=1.0 * nanometer,
    constraints=HBonds
)

# Custom Cu2+ parameters if any Cu2+ ions are present
nbforce = [f for f in system.getForces() if isinstance(f, NonbondedForce)][0]
for i in range(system.getNumParticles()):
    charge, sigma, epsilon = nbforce.getParticleParameters(i)
    if abs(charge.value_in_unit(elementary_charge) - 2.0) < 0.1:
        nbforce.setParticleParameters(
            i,
            2.0 * elementary_charge,
            0.1410 * nanometer,
            0.1935 * kilojoule_per_mole,
        )

integrator = LangevinIntegrator(
    300 * kelvin,
    1 / picosecond,
    0.002 * picoseconds,
)

gpu_platform = None
for platform_name in ('CUDA', 'OpenCL'):
    try:
        gpu_platform = Platform.getPlatformByName(platform_name)
        print(f'Using {platform_name} platform for GPU acceleration.')
        if platform_name == 'CUDA':
            gpu_platform.setPropertyDefaultValue('CudaPrecision', 'mixed')
            gpu_platform.setPropertyDefaultValue('CudaDeviceIndex', '0')
            print('Configured CUDA device index 0.')
        else:
            gpu_platform.setPropertyDefaultValue('Precision', 'mixed')
            gpu_platform.setPropertyDefaultValue('DeviceIndex', '0')
            gpu_platform.setPropertyDefaultValue('OpenCLPlatformIndex', '0')
            print('Configured OpenCL platform 0 and device index 0.')
        break
    except Exception:
        pass

if gpu_platform is None:
    raise RuntimeError('No GPU-accelerated OpenMM platform found. Install CUDA or OpenCL support for OpenMM.')

platform = gpu_platform
simulation = Simulation(modeller.topology, system, integrator, platform)
simulation.context.setPositions(modeller.positions)

print('Minimizing...')
simulation.minimizeEnergy()

print('Equilibrating...')
simulation.context.setVelocitiesToTemperature(300 * kelvin)

simulation.reporters.append(
    StateDataReporter(
        stdout,
        1000,
        step=True,
        potentialEnergy=True,
        temperature=True,
    )
)
simulation.reporters.append(DCDReporter('trajectory.dcd', 1000))

steps = 10000
print('Running production MD with GPU acceleration...')
simulation.step(steps)

print('Saving final structure...')
positions = simulation.context.getState(getPositions=True).getPositions()
with open('final.pdb', 'w') as f:
    PDBFile.writeFile(simulation.topology, positions, f)

print('Simulation complete.')
