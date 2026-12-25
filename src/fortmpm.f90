! The module users import: use fortmpm, only: ...
module fortmpm
   use mod_mpm_kinds, only: wp
   use mod_mpm_shape, only: linear_shape_functions, quadratic_shape_functions, shape_functions, is_inside, &
      linear, quadratic, max_shp
   use mod_mpm_transfer, only: particles_to_grid
   use mod_mpm_force, only: internal_force, external_force
   use mod_mpm_grid, only: update_grid
   use mod_mpm_g2p, only: pic_velocity, flip_velocity, update_particle_velocity, &
      update_strain, move_particles
   use mod_mpm_stress, only: update_stress_elastic
   use mod_mpm_model_1d, only: grid_1d, particles_1d, create_grid, create_particles, step_motion
   implicit none
   private
   public :: wp
   public :: linear_shape_functions, quadratic_shape_functions, shape_functions, is_inside
   public :: linear, quadratic, max_shp
   public :: particles_to_grid
   public :: internal_force, external_force
   public :: update_grid
   public :: pic_velocity, flip_velocity, update_particle_velocity, update_strain, move_particles
   public :: update_stress_elastic
   public :: grid_1d, particles_1d, create_grid, create_particles, step_motion
end module fortmpm
