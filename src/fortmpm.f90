! The module users import: use fortmpm, only: ...
module fortmpm
   use mod_mpm_kinds, only: wp
   use mod_mpm_constants, only: BASIS_LINEAR, BASIS_QUADRATIC, MAX_SHP
   use mod_mpm_status, only: mpm_status_t, MPM_OK, MPM_BAD_INPUT, MPM_OUTSIDE_GRID, MPM_STRESS_FAILED
   use mod_mpm_shape, only: linear_shape_functions, quadratic_shape_functions, shape_functions, combine_shape_functions, &
                            node_numbers, is_inside, shape_functions_2d
   use mod_mpm_transfer, only: particles_to_grid
   use mod_mpm_force, only: internal_force, external_force
   use mod_mpm_grid, only: fold_ghosts, update_grid, mirror_ghosts
   use mod_mpm_g2p, only: pic_velocity, flip_velocity, update_particle_velocity, &
      update_strain, move_particles
   use mod_mpm_stress, only: rotate_stress
   use mod_mpm_model_1d, only: grid_1d_t, particles_1d_t, create_grid, create_particles, step_motion
   use mod_mpm_model_2d, only: grid_2d_t, particles_2d_t, create_grid, set_wall, create_particles, disk_points, &
                               step_motion
   use mod_mpm_material, only: material_t, create_material, assign_particles, update_stress
   use mod_mpm_analysis, only: kinetic_energy, elastic_energy, centre_of_mass, frames_2d_t, create_frames, record_frame, &
                               make_folder, write_csv
   use mod_mpm_print, only: print_heading, print_result, print_columns, print_row
   use mod_mpm_plot, only: plot_history, plot_energy, draw_particles, animate_particles
   use mod_mpm_film, only: film_particles
   implicit none
   private
   public :: wp
   public :: mpm_status_t, MPM_OK, MPM_BAD_INPUT, MPM_OUTSIDE_GRID, MPM_STRESS_FAILED
   public :: linear_shape_functions, quadratic_shape_functions, shape_functions, combine_shape_functions, node_numbers, is_inside
   public :: shape_functions_2d
   public :: BASIS_LINEAR, BASIS_QUADRATIC, MAX_SHP
   public :: particles_to_grid
   public :: internal_force, external_force
   public :: fold_ghosts, update_grid, mirror_ghosts
   public :: pic_velocity, flip_velocity, update_particle_velocity, update_strain, move_particles
   public :: rotate_stress
   public :: grid_1d_t, particles_1d_t, create_grid, create_particles, step_motion
   public :: grid_2d_t, particles_2d_t, set_wall, disk_points
   public :: material_t, create_material, assign_particles, update_stress
   public :: kinetic_energy, elastic_energy, centre_of_mass, frames_2d_t, create_frames, record_frame, make_folder, write_csv
   public :: print_heading, print_result, print_columns, print_row
   public :: plot_history, plot_energy, draw_particles, animate_particles, film_particles
end module fortmpm
