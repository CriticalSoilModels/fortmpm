! The module users import: use fortmpm, only: ...
module fortmpm
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: BASIS_LINEAR, BASIS_QUADRATIC, BASIS_CUBIC, MAX_SHP, GEOM_PLANE_STRAIN, GEOM_AXISYMMETRIC, &
                                BBAR_NONE, BBAR_CELL_CENTRE, BBAR_CELL_AVERAGE, TRANSFER_PIC_FLIP, TRANSFER_APIC, PI
   use mod_mpm_status, only: mpm_status_t, MPM_OK, MPM_BAD_INPUT, MPM_OUTSIDE_GRID, MPM_STRESS_FAILED
   use mod_mpm_shape, only: linear_shape_functions, quadratic_shape_functions, cubic_shape_functions, shape_functions, &
                            combine_shape_functions, node_numbers, is_inside, shape_functions_2d
   use mod_mpm_transfer, only: particles_to_grid
   use mod_mpm_apic, only: particles_to_grid_apic, apic_velocity, particles_to_grid_apic_1d, apic_velocity_1d, &
                           particles_to_grid_apic_2d, apic_velocity_2d
   use mod_mpm_force, only: internal_force_1d, internal_force_plane_strain, internal_force_axisymmetric, external_force
   use mod_mpm_grid, only: fold_ghosts, update_grid, mirror_ghosts
   use mod_mpm_g2p, only: pic_velocity, flip_velocity, update_particle_velocity, move_particles
   use mod_mpm_strain, only: update_strain_1d, update_strain_plane_strain, update_strain_axisymmetric
   use mod_mpm_bbar, only: update_strain_plane_strain_bbar, update_strain_axisymmetric_bbar, apply_bbar_cell_average
   use mod_mpm_stress, only: rotate_stress
   use mod_mpm_model_1d, only: grid_1d_t, particles_1d_t, create_grid, create_particles, &
                               map_to_grid, solve_grid, map_to_particles
   use mod_mpm_model_2d, only: grid_2d_t, particles_2d_t, create_grid, set_wall, create_particles, &
                               create_particles_axisymmetric, create_particles_axisymmetric_at_points, disk_points, &
                               map_to_grid, solve_grid, map_to_particles
   use mod_mpm_material, only: material_t, create_material, assign_particles, update_stress
   use mod_mpm_analysis, only: kinetic_energy, elastic_energy, centre_of_mass
   implicit none
   private
   public :: wp
   public :: mpm_status_t, MPM_OK, MPM_BAD_INPUT, MPM_OUTSIDE_GRID, MPM_STRESS_FAILED
   public :: linear_shape_functions, quadratic_shape_functions, cubic_shape_functions, shape_functions, &
             combine_shape_functions, node_numbers, is_inside
   public :: shape_functions_2d
   public :: BASIS_LINEAR, BASIS_QUADRATIC, BASIS_CUBIC, MAX_SHP, GEOM_PLANE_STRAIN, GEOM_AXISYMMETRIC, &
             BBAR_NONE, BBAR_CELL_CENTRE, BBAR_CELL_AVERAGE, TRANSFER_PIC_FLIP, TRANSFER_APIC, PI
   public :: particles_to_grid
   public :: particles_to_grid_apic, apic_velocity, particles_to_grid_apic_1d, apic_velocity_1d, &
             particles_to_grid_apic_2d, apic_velocity_2d
   public :: internal_force_1d, internal_force_plane_strain, internal_force_axisymmetric, external_force
   public :: fold_ghosts, update_grid, mirror_ghosts
   public :: pic_velocity, flip_velocity, update_particle_velocity, update_strain_1d, update_strain_plane_strain, &
             update_strain_axisymmetric, update_strain_plane_strain_bbar, update_strain_axisymmetric_bbar, &
             apply_bbar_cell_average, move_particles
   public :: rotate_stress
   public :: grid_1d_t, particles_1d_t, create_grid, create_particles, map_to_grid, solve_grid, map_to_particles
   public :: grid_2d_t, particles_2d_t, set_wall, create_particles_axisymmetric, create_particles_axisymmetric_at_points, &
             disk_points
   public :: material_t, create_material, assign_particles, update_stress
   public :: kinetic_energy, elastic_energy, centre_of_mass
end module fortmpm
