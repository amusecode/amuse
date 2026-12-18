import numpy as np
from numpy.typing import NDArray
import pytest
from uclchem.model import get_species_names as _get_species_names

from amuse.datamodel import Particle, Particles
from amuse.support.testing.amusetest import TestWithMPI
from amuse.units import units as u
from amuse_uclchem.interface import UclchemInterface, Uclchem


class TestUclchemInterface(TestWithMPI):

    def test_getters_and_setters(self):
        instance = self.new_instance_of_an_optional_code(UclchemInterface)
        assert instance is not None

        instance.new_particle(1, 2, 3, 4)
        instance.new_particle(11, 12, 13, 14)

        result = instance.get_state(0)
        self.assertEquals(result['number_density'], 1)
        self.assertEquals(result['temperature'], 2)
        self.assertEquals(result['ionrate'], 3)
        self.assertEquals(result['radfield'], 4)

        result = instance.get_state(1)
        self.assertEquals(result['number_density'], 11)
        self.assertEquals(result['temperature'], 12)
        self.assertEquals(result['ionrate'], 13)
        self.assertEquals(result['radfield'], 14)

        instance.set_state(0, 5, 6, 7, 8)
        result = instance.get_state(0)
        self.assertEquals(result['number_density'], 5)
        self.assertEquals(result['temperature'], 6)
        self.assertEquals(result['ionrate'], 7)
        self.assertEquals(result['radfield'], 8)

        instance.set_number_density(0, 10)
        result = instance.get_number_density(0)
        self.assertEquals(result['number_density'], 10)

        instance.set_temperature(0, 20)
        result = instance.get_temperature(0)
        self.assertEquals(result['temperature'], 20)

        instance.set_ionrate(0, 30)
        result = instance.get_ionrate(0)
        self.assertEquals(result['ionrate'], 30)

        instance.set_radfield(0, 40)
        result = instance.get_radfield(0)
        self.assertEquals(result['radfield'], 40)

        instance.set_chemical_model('prestellarcore')
        result = instance.get_chemical_model()
        self.assertEquals(result['chem_model'], 'prestellarcore')

        H_index = _get_species_names().index('H')
        result = instance.get_species_name(H_index)
        self.assertEquals(result['name'], 'H')
        result = instance.get_species_index('H')
        self.assertEquals(result['species_index'], H_index)

        result = instance.get_time()
        self.assertEquals(result['time'], 0)

        instance.commit_particles()
        instance.set_abundance(0, 0, 5)

        result = instance.get_abundance(0, 0)
        self.assertEquals(result['abundance'], 5)

        instance.stop()

class TestUclchem(TestWithMPI):

    def generate_single_particle(self):
        p = Particle()
        p.number_density = 1e4 | u.cm**-3
        p.temperature = 10 | u.K
        p.ionrate = 1.3e-17 | u.s**-1
        p.radfield = 1 | u.habing

        return p

    def generate_two_particles(self):
        p = Particles(2)
        p[0].number_density = 1e4 | u.cm**-3
        p[0].temperature = 10 | u.K
        p[0].ionrate = 1.3e-17 | u.s**-1
        p[0].radfield = 1 | u.habing

        p[1].number_density = 1e5 | u.cm**-3
        p[1].temperature = 20 | u.K
        p[1].ionrate = 1.3e-17 | u.s**-1
        p[1].radfield = 1 | u.habing

        return p

    def _validate_particle_state(self, particle1, particle2):
        attributes = [
            'key', 'number_density', 'temperature', 'ionrate', 'radfield'
        ]
        for attr in attributes:
            self.assertEquals(getattr(particle1, attr), getattr(particle2, attr))

    def test_parameters(self):
        """Test parameters defined for Uclchem."""
        instance = self.new_instance_of_an_optional_code(Uclchem)
        assert instance is not None

        self.assertEquals(instance.parameters.chem_model, 'cloud')
        instance.parameters.chem_model = 'jshock'
        self.assertEquals(instance.parameters.chem_model, 'jshock')

        instance.stop

    def test_methods(self):
        """Test methods defined for Uclchem."""
        instance = self.new_instance_of_an_optional_code(Uclchem)
        assert instance is not None

        p = self.generate_two_particles()
        instance.particles.add_particles(p)

        new_state = [10 | u.cm**-3, 20 | u.K, 30 | u.s**-1, 40 | u.habing]
        instance.set_state(0, *new_state)
        self.assertEquals(instance.get_state(0), new_state)

        instance.set_number_density(1, 200 | u.cm**-3)
        self.assertEquals(instance.get_number_density(1), 200 | u.cm**-3)

        instance.set_temperature(1, 200 | u.K)
        self.assertEquals(instance.get_temperature(1), 200 | u.K)

        instance.set_ionrate(1, 200 | u.s**-1)
        self.assertEquals(instance.get_ionrate(1), 200 | u.s**-1)

        instance.set_radfield(1, 200 | u.habing)
        self.assertEquals(instance.get_radfield(1), 200 | u.habing)

        self.assertEquals(instance.get_number_of_particles(), 2)
        self.assertEquals(len(instance.particles), 2)

        instance.stop()

    def test_add_particle(self):
        """Test add single particle."""
        p = self.generate_single_particle()
        instance = self.new_instance_of_an_optional_code(Uclchem)
        assert instance is not None

        instance.commit_parameters()
        instance.particles.add_particle(p)

        self.assertEquals(instance.get_number_of_particles(), 1)
        self._validate_particle_state(instance.particles, p)

        instance.evolve_model(1e3 | u.yr)
        self.assertAlmostEquals(instance.model_time, 1e3| u.yr)

        instance.evolve_model(2e3 | u.yr)
        self.assertAlmostEquals(instance.model_time, 2e3| u.yr)

        instance.stop()

    def test_add_particles(self):
        """Test add 2 particles."""
        p = self.generate_two_particles()
        instance = self.new_instance_of_an_optional_code(Uclchem, redirection='none')
        assert instance is not None

        instance.commit_parameters()
        instance.particles.add_particles(p)
        instance.commit_particles()

        self.assertEquals(instance.get_number_of_particles(), 2)

        self._validate_particle_state(instance.particles, p)

        instance.stop()

    def test_add_and_remove_particle(self):
        """Add then delete a particle."""
        p = self.generate_single_particle()
        instance = self.new_instance_of_an_optional_code(Uclchem, redirection='none')
        assert instance is not None

        instance.commit_parameters()
        instance.particles.add_particle(p)

        self.assertEquals(instance.get_number_of_particles(), 1)

        instance.particles.remove_particle(instance.particles[0])
        self.assertEquals(instance.get_number_of_particles(), 0)
        self.assertEquals(instance.particles.is_empty(), True)

        instance.stop()

    def test_add_and_remove_particles(self):
        """Test add and delete multiple particles."""
        p1 = self.generate_two_particles()
        instance = self.new_instance_of_an_optional_code(Uclchem, redirection='none')
        assert instance is not None

        instance.commit_parameters()
        instance.particles.add_particles(p1)

        self._validate_particle_state(instance.particles[0], p1[0])
        self._validate_particle_state(instance.particles[1], p1[1])

        self.assertEquals(instance.get_number_of_particles(), 2)

        instance.particles.remove_particle(instance.particles[1])

        self.assertEquals(instance.get_number_of_particles(), 1)
        self._validate_particle_state(instance.particles[0], p1[0])

        p2 = self.generate_two_particles()
        instance.particles.add_particles(p2)

        self.assertEquals(instance.get_number_of_particles(), 3)

        instance.particles.remove_particles(instance.particles)
        self.assertEquals(instance.get_number_of_particles(), 0)
        self.assertEquals(instance.particles.is_empty(), True)

        instance.stop()

    def test_setting_abundance(self):
        """Test setting a single chemical abundance for a particle."""
        instance = self.new_instance_of_an_optional_code(Uclchem, redirection='none')
        assert instance is not None

        p = self.generate_two_particles()
        instance.particles.add_particles(p)
        instance.commit_particles()

        instance.set_abundance(0, 0, 5)
        assert instance.get_abundance(0, 0) == 5

        instance.set_abundance(1, 230, 0.45283)
        assert instance.get_abundance(1, 230) == 0.45283

        instance.stop()

    def test_setting_abundances(self):
        """Test setting all abundances of a particle from an array."""
        instance = self.new_instance_of_an_optional_code(Uclchem)
        assert instance is not None

        p = self.generate_two_particles()
        instance.particles.add_particles(p)
        instance.commit_particles()

        abundances = np.random.rand(335)

        instance.set_abundances(0, abundances)
        assert np.all(instance.particles.abundances[0,:] == abundances)
        assert np.all(instance.particles.abundances[1,:] == np.zeros(335))

        instance.stop()

    def test_evolve_abundances(self):
        """
        Test evolving a cloud model and getting the abundances.
        The expected abundances are from evolving a cloud model
        in UCLCHEM for 1e6 years.
        """
        # expected abundances
        abundances = self._cloud_abundances()
        p = self.generate_single_particle()

        instance = self.new_instance_of_an_optional_code(Uclchem)
        assert instance is not None

        instance.set_chemical_model = 'cloud'
        instance.commit_parameters()

        instance.particles.add_particle(p)
        instance.commit_particles()

        instance.evolve_model(1e6 | u.yr)

        self.assertAlmostRelativeEquals(
            instance.particles.abundances,
            abundances,
            places=3
        )

        instance.stop()

    def test_evolve_model(self):
        """
        Test evolve model. The expected abundances are from
        a standalone identical Uclchem run.
        """
        p = Particle()
        p.number_density = 10010.000467300415 | u.cm**-3
        p.temperature = 10.0 | u.K
        p.ionrate = 1.3e-17 | u.s**-1
        p.radfield = 1 | u.habing

        instance = self.new_instance_of_an_optional_code(Uclchem, redirection='none')
        assert instance is not None

        instance.parameters.chem_model = 'cloud'
        instance.commit_parameters()

        instance.particles.add_particle(p)
        instance.commit_particles()

        instance.evolve_model(1e6 | u.yr)
        abund = instance.get_abundances_by_name(0, ['H', 'H2', 'H2O', 'CO', 'CH3OH'])

        expected_abundances = [
            0.42978606785551043,
            0.2846807422845733,
            7.296065741728477e-08,
            2.339049853445891e-05,
            1.1626061850102629e-07,
        ]

        for a, ea in zip(abund[0], expected_abundances):
            self.assertAlmostEqual(a, ea, places=3)

        instance.stop()

    def test_delete_particles_and_abundances(self):
        """Test deleting particles deletes abundances correctly."""
        instance = self.new_instance_of_an_optional_code(Uclchem, redirection='none')
        assert instance is not None

        N_particles = 5
        parts = Particles(N_particles)
        parts.number_density = np.random.rand(N_particles)*1.e5 | u.cm**-3
        parts.temperature = np.random.rand(N_particles)*50 | u.K
        parts.ionrate = np.random.rand(N_particles)*2.e-17 | u.s**-1
        parts.radfield = np.random.rand(N_particles)* 1 | u.habing

        instance.particles.add_particles(parts)
        instance.commit_particles()

        instance.evolve_model(10 | u.yr)

        N_species = len(instance.species)
        abundances = instance.particles.abundances
        self.assertEquals(abundances.shape, (N_particles, N_species))
        self.assertEquals(instance.get_number_of_particles(), N_particles)

        instance.particles.remove_particle(parts[0])
        instance.recommit_particles()
        self.assertEquals(instance.get_number_of_particles(), N_particles-1)
        self.assertEquals(instance.particles.abundances.shape, (N_particles-1, N_species))
        self.assertEquals(instance.particles.abundances.shape, abundances[1:, :].shape)
        self.assertEquals(instance.particles.abundances, abundances[1:, :])

        instance.particles.remove_particle(parts[1:3])
        instance.recommit_particles()
        self.assertEquals(instance.get_number_of_particles(), N_particles-3)
        self.assertEquals(instance.particles.abundances.shape, (N_particles-3, N_species))
        self.assertEquals(instance.particles.abundances, abundances[3:, :])

        instance.particles.remove_particles(parts[3:])
        instance.recommit_particles()
        self.assertEquals(instance.get_number_of_particles(), 0)

        instance.stop()

    def test_species_index(self):
        """Test querying species."""
        instance = self.new_instance_of_an_optional_code(Uclchem)
        assert instance is not None

        species = instance.species
        for name, index in species.items():
            self.assertEquals(
                instance.species[name], instance.get_species_index(name)
            )

            self.assertEquals(
                name, instance.get_species_name(index)
            )

        first, last = instance.get_firstlast_species_index()
        for i in (first, last):
            name = instance.get_species_name(i)
            idx = instance.get_species_index(name)
            assert idx == i, f"boundary mismatch at i={i}: name={name}, got idx={idx}"

        for i in range(first, last + 1):
            name = instance.get_species_name(i)
            idx = instance.get_species_index(name)
            assert idx == i, f"mismatch at i={i}: name={name!r}, idx={idx}"

        instance.cleanup_code()
        instance.stop()

    def test_species_index_vectorized(self):
        print("Test querying species with arrays.")
        instance = self.new_instance_of_an_optional_code(Uclchem)
        assert instance is not None

        species = instance.species
        chem_names = list(species.keys())
        indices = list(species.values())

        vec_indices = instance.get_species_index(chem_names)
        assert len(vec_indices) == len(chem_names), (
            f'length mismatch: {len(vec_indices)} indices for {len(chem_names)} names'
        )
        for name, vec_idx, scalar_idx in zip(chem_names, vec_indices, indices):
            assert vec_idx == scalar_idx, (
                f'vectorized get_species_index mismatch for {name!r}: '
                f'vector={vec_idx}, scalar={scalar_idx}'
            )

        reversed_names = chem_names[::-1]
        vec_reversed = instance.get_species_index(reversed_names)
        assert list(vec_reversed) == [species[n] for n in reversed_names], (
            'vectorized get_species_index does not preserve input order'
        )

        np_names = np.array(chem_names)
        vec_np = instance.get_species_index(np_names)
        assert list(vec_np) == indices, (
            'get_species_index fails or diverges on np.ndarray input vs list input'
        )
        single = instance.get_species_index([chem_names[0]])
        assert hasattr(single, '__len__') and len(single) == 1, (
            f'single-element array input returned non-array result: {single!r}'
        )
        assert single[0] == species[chem_names[0]]

        instance.cleanup_code()
        instance.stop()

    def test_get_abundance(self):
        """Test getting abundances"""

        instance = self.new_instance_of_an_optional_code(Uclchem)
        assert instance is not None

        cloud = self.generate_two_particles()
        cloud.index = range(len(cloud))
        instance.particles.add_particles(cloud)
        instance.commit_particles()

        reference_abundances = {
            'H': 0.76875095999999998,
            'H2': 0.0023031866999999998,
            'H+': 5.8058537999999997e-09,
            'HE': 0.23894584999999999,
        }

        for p in cloud.index:
            for species, value in reference_abundances.items():
                instance.set_abundance(p, instance.species[species], value)


        for species, expected in reference_abundances.items():
            result = instance.get_abundance(1, instance.species[species])
            self.assertAlmostRelativeEquals(result, expected, 7)

        instance.cleanup_code()
        instance.stop()

    def test_set_abundance(self):
        """Test set_abundances."""
        instance = self.new_instance_of_an_optional_code(Uclchem)
        assert instance is not None

        cloud = self.generate_two_particles()
        instance.particles.add_particles(cloud)
        instance.commit_particles()
        instance.set_abundance(1, instance.species['H2'], 0.0023031866999999998)

        result = instance.get_abundance(1, instance.species['H2'])
        self.assertEquals(result, 0.0023031866999999998)

        instance.cleanup_code()
        instance.stop()

    def test_set_abundances(self):
        """Test setting abundances from an array."""
        instance = self.new_instance_of_an_optional_code(Uclchem)
        assert instance is not None

        cloud = self.generate_two_particles()
        instance.particles.add_particles(cloud)
        instance.commit_particles()

        n_species = len(instance.species)
        abundances = np.zeros(n_species)
        abundances[instance.species['H']] = 0.76875095999999998
        abundances[instance.species['H2']] = 0.0023031866999999998
        abundances[instance.species['H+']] = 5.8058537999999997e-09
        abundances[instance.species['HE']] = 0.23894584999999999

        instance.set_abundances(0, abundances)
        instance.set_abundances(1, abundances*2)

        for species, expected in [
            ('H', 0.76875095999999998),
            ('H2', 0.0023031866999999998),
            ('H+', 5.8058537999999997e-09),
            ('HE', 0.23894584999999999),
        ]:
            result = instance.get_abundance(0, instance.species[species])
            self.assertEquals(result, expected)
            result = instance.get_abundance(1, instance.species[species])
            self.assertAlmostRelativeEquals(result, expected*2, 7)

        instance.cleanup_code()
        instance.stop()

    def test_get_abundances_by_name(self):
        """Test getting abundances by name."""
        instance = self.new_instance_of_an_optional_code(Uclchem)
        assert instance is not None

        N_particles = 4
        cloud = Particles(N_particles)
        for i in range(N_particles):
            cloud[i].number_density = 1e4 | u.cm**-3
            cloud[i].temperature = 10 | u.K
            cloud[i].ionrate = 1.3e-17 | u.s**-1
            cloud[i].radfield = 1 | u.habing

        cloud.index = range(len(cloud))
        instance.particles.add_particles(cloud)
        instance.commit_particles()

        start_abund = instance.particles.abundances.copy()
        reference_abundances = {
            'H': 0.76875095999999998,
            'H2': 0.0023031866999999998,
            'H+': 5.8058537999999997e-09,
            'HE': 0.23894584999999999,
        }

        # give each particle increasing abundances
        for i, p in enumerate(cloud.index):
            for species, value in reference_abundances.items():
                instance.set_abundance(p, instance.species[species], value+i)

        species_names = list(reference_abundances.keys())
        species_indices = instance.get_species_index(species_names)

        abundances = instance.particles.abundances.copy()
        self.assertEquals(
            abundances.shape, (N_particles, len(instance.species))
        )

        # check that only requested abundances were mutated
        non_target_mask = np.ones(len(instance.species), dtype=bool)
        non_target_mask[species_indices] = False
        self.assertAlmostRelativeEquals(
            abundances[:, non_target_mask],
            start_abund[:, non_target_mask],
            7
        )

        # ####################################
        # CASE 1: single index, single species
        # ####################################
        idx = 0
        result_single = instance.get_abundances_by_name(idx, 'H')

        self.assertIsInstance(result_single, np.ndarray)
        # 1 particle, 1 abundance
        self.assertEquals(result_single.shape, (1,1))

        # check that result matches reference abundance
        self.assertAlmostRelativeEquals(
            result_single[0], reference_abundances['H'], 7
        )

        # check that particle abundances match abundances
        self.assertAlmostRelativeEquals(
            instance.particles.abundances[idx, :],
            abundances[idx, :],
            7
        )
        abunds_1 = start_abund.copy()
        abunds_1[idx, species_indices] = [ref for ref in reference_abundances.values()]
        self.assertAlmostRelativeEquals(
            instance.particles.abundances[idx, :],
            abunds_1[idx, :],
            7
        )

        # ######################################
        # CASE 2: single index, multiple species
        # ######################################
        idx = 1
        # sequence-of-names input, order must be preserved
        result_seq = instance.get_abundances_by_name(idx, species_names)

        self.assertIsInstance(result_seq, np.ndarray)
        # 1 particle, multiple abundances
        self.assertEquals(result_seq.shape, (1, len(species_names)))

        # check that particle abundances match abundances
        for res, name in zip(result_seq[0], species_names):
            self.assertAlmostRelativeEquals(
                res, reference_abundances[name]+1, 7
            )

        self.assertAlmostRelativeEquals(
            instance.particles.abundances[idx, :],
            abundances[idx, :],
            7
        )

        # ########################################
        # CASE 3: multiple indices, single species
        # ########################################
        idxs = [0, 1, 2, 3]
        result_seq = instance.get_abundances_by_name(idxs, 'H')

        self.assertIsInstance(result_seq, np.ndarray)
        # 4 particles, 1 abundance
        self.assertEquals(result_seq.shape, (4,1))

        for i, res in enumerate(result_seq):
            self.assertAlmostRelativeEquals(
                res, reference_abundances['H']+i, 7
            )

        for idx in idxs:
            self.assertAlmostRelativeEquals(
                instance.particles.abundances[idx, :],
                abundances[idx, :],
                7
            )

        # ##########################################
        # CASE 4: multiple indices, multiple species
        # ##########################################
        idxs = np.asarray([0, 1, 2, 3])
        shuffled_names = [species_names[2], species_names[0], species_names[3], species_names[1]]
        result_seq = instance.get_abundances_by_name(idxs, shuffled_names)

        self.assertIsInstance(result_seq, np.ndarray)
        # 4 particles, 4 abundances
        self.assertEquals(result_seq.shape, (4,4))

        # check that particle abundances match abundances
        for i, res in enumerate(result_seq):
            expected_row = [reference_abundances[name] + i for name in shuffled_names]
            self.assertAlmostRelativeEquals(res, expected_row, 7)

        # ##################
        # CASE 5: Edge cases
        # ##################
        with pytest.raises(ValueError):
            instance.get_abundances_by_name([], 'H')
        with pytest.raises(ValueError):
            instance.get_abundances_by_name(0, [])

        instance.cleanup_code()
        instance.stop()

    def test_state_leak(self):
        """Test that the previous state does not leak into the next."""
        p = Particles(3)
        p[0].number_density = 10 | u.cm**-3
        p[0].temperature = 300 | u.K
        p[0].ionrate = 1.3e-17 | u.s**-1
        p[0].radfield = 1 | u.habing
        p[1].number_density = 1e4 | u.cm**-3
        p[1].temperature = 50 | u.K
        p[1].ionrate = 1.3e-17 | u.s**-1
        p[1].radfield = 1 | u.habing
        p[2].number_density = 10 | u.cm**-3
        p[2].temperature = 300 | u.K
        p[2].ionrate = 1.3e-17 | u.s**-1
        p[2].radfield = 1 | u.habing

        instance = self.new_instance_of_an_optional_code(Uclchem)
        assert instance is not None

        instance.particles.add_particles(p)
        instance.commit_particles()
        instance.evolve_model(10 | u.yr)

        abundances = instance.particles.abundances
        particles = instance.particles
        assert abundances.shape == (3, len(instance.species))

        self.assertAlmostRelativeEquals(abundances[0,:], abundances[2,:])
        assert not np.array_equal(abundances[0, :], abundances[1, :])

        self.assertAlmostEquals(particles[0].number_density, particles[2].number_density)
        self.assertAlmostEquals(particles[0].temperature, particles[2].temperature)
        self.assertAlmostEquals(particles[0].ionrate, particles[2].ionrate)
        self.assertAlmostEquals(particles[0].radfield, particles[2].radfield)

        instance.cleanup_code()
        instance.stop()

    def test_starting_abundances(self):
        """Test that starting abundances are correctly set after each timestep."""
        instance = self.new_instance_of_an_optional_code(Uclchem)
        assert instance is not None

        p = self.generate_two_particles()
        instance.particles.add_particles(p)
        instance.commit_particles

        instance.evolve_model(10 | u.yr)
        abundances_t1 = instance.particles.abundances

        instance.evolve_model(20 | u.yr)
        abundances_t2 = instance.particles.abundances

        assert not np.array_equal(abundances_t1[0,:], abundances_t2[0,:])
        assert not np.array_equal(abundances_t1[1,:], abundances_t2[1,:])

        # 1e-30 is the default starting abundances in Uclchem
        assert not np.all(abundances_t2[0, :] == 1e-30)
        assert not np.all(abundances_t2[0, :] == abundances_t2.flat[0])

        instance.cleanup_code()
        instance.stop()

    def _cloud_abundances(self) -> NDArray:
        """Expected abundances for `test_evolve_abundances`."""
        return np.array([
            4.29867652e-01, 5.33067238e-09, 2.84640026e-01, 3.92638212e-13,
            5.62981236e-11, 9.99457971e-02, 7.34871490e-10, 6.23884985e-15,
            6.61186266e-07, 1.16713259e-09, 2.58753089e-08, 5.28385713e-15,
            8.08106701e-14, 6.95617120e-15, 2.16207389e-06, 9.29245480e-12,
            6.47934846e-09, 3.75065733e-13, 1.84553953e-09, 2.04476054e-15,
            9.67583008e-08, 3.31824285e-14, 2.16126692e-09, 4.48334269e-15,
            7.36862469e-06, 9.45546090e-16, 3.23264486e-16, 1.47576173e-08,
            1.51733906e-13, 6.26265638e-08, 2.36447069e-12, 7.30686438e-08,
            6.14903465e-13, 1.05327169e-15, 6.12994680e-15, 5.30832957e-10,
            2.75349042e-16, 2.42060790e-07, 3.24463604e-10, 8.44840566e-10,
            3.18473404e-16, 9.92111222e-09, 1.40738935e-14, 2.06108330e-08,
            1.93772227e-15, 1.00000000e-30, 1.85992593e-07, 2.21352997e-15,
            1.84676177e-10, 2.34434335e-05, 3.59926608e-15, 4.30895381e-14,
            4.05568994e-14, 7.53907944e-07, 6.17665884e-16, 1.75611882e-07,
            1.78753528e-09, 3.38535436e-09, 5.17772920e-09, 6.15142602e-13,
            6.65054897e-14, 1.40689687e-11, 3.46400595e-13, 6.28209451e-17,
            1.00000000e-30, 4.77837041e-08, 8.07529325e-14, 3.05375724e-08,
            5.11535548e-14, 5.06614871e-18, 5.38859163e-17, 5.14551710e-08,
            1.31790159e-13, 4.91301050e-10, 1.24196131e-16, 1.49951242e-23,
            9.47001835e-22, 1.49798995e-09, 1.16363311e-07, 3.87453234e-17,
            5.32336558e-08, 2.68571185e-14, 1.07704880e-06, 8.74849684e-10,
            2.60009586e-24, 1.00000000e-30, 6.61960105e-16, 8.35479449e-09,
            1.03620722e-14, 3.57659159e-15, 2.35763225e-18, 1.03646422e-28,
            1.53345460e-09, 3.21047472e-15, 4.31651923e-09, 4.28109758e-11,
            2.24663783e-17, 7.68833145e-17, 9.91096201e-10, 2.74025463e-17,
            1.48451794e-22, 4.65221031e-11, 4.16753311e-16, 1.00000000e-30,
            1.73270283e-18, 4.35681622e-13, 7.53493422e-13, 1.82843035e-14,
            1.87958464e-19, 1.81460904e-11, 3.60394059e-29, 4.18079857e-12,
            3.98674048e-17, 2.60427356e-14, 1.59760649e-17, 6.98881100e-08,
            2.20685942e-08, 2.34120519e-14, 3.25640500e-08, 4.63125346e-14,
            6.59944296e-12, 8.61321330e-17, 5.72095022e-15, 4.36786458e-14,
            3.70879825e-13, 2.07303766e-11, 1.00000000e-30, 2.07472135e-30,
            1.65200495e-09, 6.71809900e-15, 3.48904482e-10, 4.76144181e-11,
            1.25240773e-09, 1.61954668e-14, 1.00000000e-30, 9.88781546e-16,
            6.40320291e-17, 5.27448119e-12, 1.63659539e-14, 1.00000000e-30,
            2.54120273e-17, 7.81103216e-13, 1.99958788e-10, 2.85652058e-19,
            5.10505918e-11, 1.76969412e-19, 8.88999006e-17, 2.44070343e-09,
            1.05413585e-15, 3.23422397e-09, 2.33221818e-16, 1.15993227e-17,
            5.12677237e-16, 3.26103989e-19, 1.05315249e-16, 1.00000000e-30,
            1.00000000e-30, 1.89237385e-09, 3.33218187e-15, 1.88080346e-21,
            2.31287045e-15, 9.56214577e-13, 1.00361536e-16, 1.59948199e-22,
            1.13035714e-17, 2.16684822e-12, 3.00001440e-08, 6.42088645e-09,
            5.95724552e-07, 2.17545779e-09, 1.68289284e-09, 1.80923876e-09,
            6.54282487e-09, 2.85820296e-09, 6.50092161e-09, 1.12157219e-07,
            6.56585872e-09, 2.08809622e-08, 3.77398803e-07, 2.29755951e-08,
            1.28318013e-06, 9.66441757e-11, 3.18203834e-08, 2.92886032e-10,
            9.52828557e-10, 7.20690411e-11, 2.46509993e-08, 1.16883313e-11,
            1.00000000e-30, 1.18559494e-07, 8.59077607e-08, 3.64475315e-15,
            2.35662551e-10, 5.59781129e-10, 1.39133047e-07, 1.00000000e-30,
            1.03566257e-09, 3.22905378e-09, 6.84916808e-08, 1.02075220e-09,
            2.30295680e-08, 5.28567759e-11, 2.25186623e-08, 1.00449502e-09,
            5.01544238e-09, 2.39133348e-06, 2.30975622e-08, 2.16011206e-09,
            3.06289051e-16, 1.17846933e-09, 6.29412369e-08, 9.42334332e-12,
            5.61383731e-10, 1.00000000e-30, 1.00000000e-30, 4.69934123e-14,
            5.98066461e-14, 1.57739342e-12, 3.27956406e-30, 4.49823400e-12,
            8.91981383e-17, 8.07791544e-17, 8.89393417e-11, 1.00525569e-10,
            6.08524723e-09, 4.05082287e-13, 9.85873631e-11, 8.31165127e-11,
            1.00000000e-30, 1.00000000e-30, 1.84389007e-09, 3.62463038e-12,
            9.33351141e-11, 9.61276103e-10, 1.00000000e-30, 3.28069322e-13,
            1.00000000e-30, 1.00000000e-30, 8.22227173e-12, 3.85237817e-12,
            6.20124940e-18, 2.42626570e-10, 9.64359413e-11, 7.34067973e-18,
            1.00000000e-30, 1.48922749e-16, 2.63303667e-12, 2.44006487e-12,
            5.98774646e-11, 1.27292367e-04, 1.42562286e-05, 5.36064664e-05,
            2.88956367e-05, 2.76548225e-06, 9.44097662e-06, 1.30085252e-05,
            1.71576904e-05, 1.41799391e-05, 8.34829165e-06, 4.73863793e-06,
            4.17635206e-05, 2.24242453e-05, 6.33990240e-05, 1.11300594e-04,
            8.91353225e-08, 1.98179436e-06, 5.80957693e-08, 1.83062339e-08,
            1.15431410e-07, 4.01868783e-07, 2.70851718e-11, 2.33350523e-30,
            1.82876394e-05, 1.19156220e-06, 2.79061668e-14, 6.38103490e-10,
            1.33590962e-06, 1.54490213e-05, 1.08012664e-30, 2.15907691e-08,
            2.19656571e-08, 3.53217111e-06, 8.47062762e-08, 6.66178886e-06,
            4.19591066e-10, 9.80615262e-07, 4.81806711e-08, 3.13611064e-08,
            3.67628022e-05, 2.97032450e-08, 5.11604132e-07, 1.13838720e-15,
            2.69298730e-08, 1.70016320e-06, 1.48242165e-08, 1.31545500e-08,
            1.08758797e-30, 9.10482322e-29, 2.37193991e-12, 5.35642667e-13,
            2.45592928e-11, 1.80244341e-28, 8.41412279e-11, 4.23560988e-15,
            9.03281417e-17, 1.39882081e-08, 6.44132146e-08, 8.12761607e-08,
            1.44148643e-12, 1.02494689e-08, 9.31826818e-11, 4.24952536e-30,
            9.16862145e-29, 1.73139446e-09, 2.35777014e-11, 4.81635543e-10,
            1.24987977e-09, 9.04102498e-29, 1.12884399e-12, 6.26940577e-30,
            3.78599382e-30, 1.46721758e-11, 2.33185162e-11, 1.12303721e-16,
            2.91448311e-09, 1.68673021e-10, 2.27900701e-16, 3.43516546e-29,
            7.02990008e-16, 7.08602320e-12, 3.10568535e-12, 9.03603793e-11,
            1.03416070e-05, 6.22125879e-04, 5.49562832e-06
        ])
