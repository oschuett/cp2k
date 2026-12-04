!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

MODULE cp_dbcsr_api
   USE dbcsr_api,                       ONLY: &
        dbcsr_add_prv => dbcsr_add, dbcsr_clear_mempools, dbcsr_clear_prv => dbcsr_clear, &
        dbcsr_complete_redistribute_prv => dbcsr_complete_redistribute, &
        dbcsr_convert_offsets_to_sizes, dbcsr_convert_sizes_to_offsets, &
        dbcsr_copy_prv => dbcsr_copy, dbcsr_create_prv => dbcsr_create, &
        dbcsr_desymmetrize_prv => dbcsr_desymmetrize, dbcsr_distribute_prv => dbcsr_distribute, &
        dbcsr_distribution_get_num_images, dbcsr_distribution_get_prv => dbcsr_distribution_get, &
        dbcsr_distribution_hold_prv => dbcsr_distribution_hold, &
        dbcsr_distribution_new_prv => dbcsr_distribution_new, &
        dbcsr_distribution_release_prv => dbcsr_distribution_release, &
        dbcsr_distribution_type_prv => dbcsr_distribution_type, dbcsr_dot_prv => dbcsr_dot, &
        dbcsr_filter_prv => dbcsr_filter, dbcsr_finalize_lib, &
        dbcsr_finalize_prv => dbcsr_finalize, dbcsr_get_block_p_prv => dbcsr_get_block_p, &
        dbcsr_get_data_size_prv => dbcsr_get_data_size, dbcsr_get_default_config, &
        dbcsr_get_info_prv => dbcsr_get_info, dbcsr_get_matrix_type_prv => dbcsr_get_matrix_type, &
        dbcsr_get_num_blocks_prv => dbcsr_get_num_blocks, &
        dbcsr_get_occupation_prv => dbcsr_get_occupation, &
        dbcsr_get_stored_coordinates_prv => dbcsr_get_stored_coordinates, &
        dbcsr_has_symmetry_prv => dbcsr_has_symmetry, dbcsr_init_lib, &
        dbcsr_iterator_blocks_left_prv => dbcsr_iterator_blocks_left, &
        dbcsr_iterator_next_block_prv => dbcsr_iterator_next_block, &
        dbcsr_iterator_start_prv => dbcsr_iterator_start, &
        dbcsr_iterator_stop_prv => dbcsr_iterator_stop, &
        dbcsr_iterator_type_prv => dbcsr_iterator_type, &
        dbcsr_mp_grid_setup_prv => dbcsr_mp_grid_setup, dbcsr_multiply_prv => dbcsr_multiply, &
        dbcsr_no_transpose, dbcsr_print_config, dbcsr_print_statistics, &
        dbcsr_put_block_prv => dbcsr_put_block, dbcsr_release_prv => dbcsr_release, &
        dbcsr_replicate_all_prv => dbcsr_replicate_all, &
        dbcsr_reserve_blocks_prv => dbcsr_reserve_blocks, dbcsr_reset_randmat_seed, &
        dbcsr_run_tests, dbcsr_scale_prv => dbcsr_scale, dbcsr_set_config, &
        dbcsr_set_prv => dbcsr_set, dbcsr_sum_replicated_prv => dbcsr_sum_replicated, &
        dbcsr_test_mm, dbcsr_transpose, dbcsr_transposed_prv => dbcsr_transposed, &
        dbcsr_type_antisymmetric, dbcsr_type_no_symmetry, dbcsr_type_prv => dbcsr_type, &
        dbcsr_type_real_8, dbcsr_type_symmetric, dbcsr_valid_index_prv => dbcsr_valid_index, &
        dbcsr_verify_matrix_prv => dbcsr_verify_matrix, dbcsr_work_create_prv => dbcsr_work_create
   USE dbm_api,                         ONLY: &
        dbm_add, dbm_clear, dbm_copy, dbm_create, dbm_create_from_template, &
        dbm_distribution_is_same, dbm_distribution_new, dbm_distribution_obj, dbm_get_block_p, &
        dbm_get_col_block_sizes, dbm_get_distribution, dbm_get_local_cols, dbm_get_local_rows, &
        dbm_get_name, dbm_get_nze, dbm_get_row_block_sizes, dbm_iterator, &
        dbm_iterator_blocks_left, dbm_iterator_next_block, dbm_iterator_num_blocks, &
        dbm_iterator_start, dbm_iterator_stop, dbm_multiply, dbm_redistribute, dbm_release, &
        dbm_reserve_blocks, dbm_scale, dbm_type, dbm_zero
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE message_passing,                 ONLY: mp_comm_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   ! constants
   PUBLIC :: dbcsr_type_no_symmetry
   PUBLIC :: dbcsr_type_symmetric
   PUBLIC :: dbcsr_type_antisymmetric
   PUBLIC :: dbcsr_transpose
   PUBLIC :: dbcsr_no_transpose

   ! types
   PUBLIC :: dbcsr_type
   PUBLIC :: dbcsr_p_type
   PUBLIC :: dbcsr_distribution_type
   PUBLIC :: dbcsr_iterator_type

   ! lib init/finalize
   PUBLIC :: dbcsr_clear_mempools
   PUBLIC :: dbcsr_init_lib
   PUBLIC :: dbcsr_finalize_lib
   PUBLIC :: dbcsr_set_config
   PUBLIC :: dbcsr_get_default_config
   PUBLIC :: dbcsr_print_config
   PUBLIC :: dbcsr_reset_randmat_seed
   PUBLIC :: dbcsr_mp_grid_setup
   PUBLIC :: dbcsr_print_statistics

   ! create / release
   PUBLIC :: dbcsr_distribution_hold
   PUBLIC :: dbcsr_distribution_release
   PUBLIC :: dbcsr_distribution_new
   PUBLIC :: dbcsr_create
   PUBLIC :: dbcsr_init_p
   PUBLIC :: dbcsr_release
   PUBLIC :: dbcsr_release_p
   PUBLIC :: dbcsr_deallocate_matrix

   ! primitive matrix operations
   PUBLIC :: dbcsr_set
   PUBLIC :: dbcsr_add
   PUBLIC :: dbcsr_scale
   PUBLIC :: dbcsr_transposed
   PUBLIC :: dbcsr_multiply
   PUBLIC :: dbcsr_copy
   PUBLIC :: dbcsr_desymmetrize
   PUBLIC :: dbcsr_filter
   PUBLIC :: dbcsr_complete_redistribute
   PUBLIC :: dbcsr_reserve_blocks
   PUBLIC :: dbcsr_put_block
   PUBLIC :: dbcsr_get_block_p
   PUBLIC :: dbcsr_get_readonly_block_p
   PUBLIC :: dbcsr_clear

   ! iterator
   PUBLIC :: dbcsr_iterator_start
   PUBLIC :: dbcsr_iterator_readonly_start
   PUBLIC :: dbcsr_iterator_stop
   PUBLIC :: dbcsr_iterator_blocks_left
   PUBLIC :: dbcsr_iterator_next_block

   ! getters
   PUBLIC :: dbcsr_get_info
   PUBLIC :: dbcsr_distribution_get
   PUBLIC :: dbcsr_get_matrix_type
   PUBLIC :: dbcsr_get_occupation
   PUBLIC :: dbcsr_get_num_blocks
   PUBLIC :: dbcsr_get_data_size
   PUBLIC :: dbcsr_has_symmetry
   PUBLIC :: dbcsr_get_stored_coordinates
   PUBLIC :: dbcsr_valid_index

   ! work operations
   PUBLIC :: dbcsr_work_create
   PUBLIC :: dbcsr_verify_matrix
   PUBLIC :: dbcsr_finalize

   ! replication
   PUBLIC :: dbcsr_replicate_all
   PUBLIC :: dbcsr_sum_replicated
   PUBLIC :: dbcsr_distribute

   ! misc
   PUBLIC :: dbcsr_distribution_get_num_images
   PUBLIC :: dbcsr_convert_offsets_to_sizes
   PUBLIC :: dbcsr_convert_sizes_to_offsets
   PUBLIC :: dbcsr_run_tests
   PUBLIC :: dbcsr_test_mm
   PUBLIC :: dbcsr_dot_threadsafe

   TYPE dbcsr_p_type
      TYPE(dbcsr_type), POINTER :: matrix => Null()
   END TYPE dbcsr_p_type

   TYPE dbcsr_type
      PRIVATE
      TYPE(dbcsr_type_prv)  :: dbcsr = dbcsr_type_prv()
      TYPE(dbm_type) :: dbm = dbm_type()
      CHARACTER :: matrix_type = dbcsr_type_no_symmetry
   END TYPE dbcsr_type

   TYPE dbcsr_distribution_type
      PRIVATE
      TYPE(dbcsr_distribution_type_prv) :: dbcsr = dbcsr_distribution_type_prv()
      TYPE(dbm_distribution_obj)        :: dbm = dbm_distribution_obj()
   END TYPE dbcsr_distribution_type

   TYPE dbcsr_iterator_type
      PRIVATE
      TYPE(dbcsr_iterator_type_prv)  :: dbcsr = dbcsr_iterator_type_prv()
      TYPE(dbm_iterator) :: dbm = dbm_iterator()
   END TYPE dbcsr_iterator_type

   INTERFACE dbcsr_create
      MODULE PROCEDURE dbcsr_create_new, dbcsr_create_template
   END INTERFACE

   LOGICAL, PARAMETER, PRIVATE :: USE_DBCSR_BACKEND = .TRUE.

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
! **************************************************************************************************
   SUBROUTINE dbcsr_init_p(matrix)
      TYPE(dbcsr_type), POINTER                          :: matrix

      IF (ASSOCIATED(matrix)) THEN
         CALL dbcsr_release(matrix)
         DEALLOCATE (matrix)
      END IF

      ALLOCATE (matrix)
   END SUBROUTINE dbcsr_init_p

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
! **************************************************************************************************
   SUBROUTINE dbcsr_release_p(matrix)
      TYPE(dbcsr_type), POINTER                          :: matrix

      IF (ASSOCIATED(matrix)) THEN
         CALL dbcsr_release(matrix)
         DEALLOCATE (matrix)
      END IF
   END SUBROUTINE dbcsr_release_p

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
! **************************************************************************************************
   SUBROUTINE dbcsr_deallocate_matrix(matrix)
      TYPE(dbcsr_type), POINTER                          :: matrix

      CALL dbcsr_release(matrix)
      IF (dbcsr_valid_index(matrix)) THEN
         CALL cp_abort(__LOCATION__, &
                       'You should not "deallocate" a referenced matrix. '// &
                       'Avoid pointers to DBCSR matrices.')
      END IF
      DEALLOCATE (matrix)
   END SUBROUTINE dbcsr_deallocate_matrix

! **************************************************************************************************
!> \brief ...
!> \param matrix_a ...
!> \param matrix_b ...
!> \param alpha_scalar ...
!> \param beta_scalar ...
! **************************************************************************************************
   SUBROUTINE dbcsr_add(matrix_a, matrix_b, alpha_scalar, beta_scalar)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_a
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_b
      REAL(KIND=dp), INTENT(IN)                          :: alpha_scalar, beta_scalar

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_add_prv(matrix_a%dbcsr, matrix_b%dbcsr, alpha_scalar, beta_scalar)
      ELSE
         IF ((matrix_a%matrix_type /= dbcsr_type_no_symmetry) .NEQV. &
             (matrix_b%matrix_type /= dbcsr_type_no_symmetry)) THEN
            CPABORT("Summing general with symmetric matrix NYI")
         END IF
         IF (alpha_scalar /= 1.0_dp .OR. beta_scalar /= 1.0_dp) CPABORT("Not yet implemented for DBM.")
         CALL dbm_add(matrix_a%dbm, matrix_b%dbm)
      END IF
   END SUBROUTINE dbcsr_add

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
! **************************************************************************************************
   SUBROUTINE dbcsr_clear(matrix)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_clear_prv(matrix%dbcsr)
      ELSE
         CALL dbm_clear(matrix%dbm)
      END IF
   END SUBROUTINE dbcsr_clear

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \param redist ...
! **************************************************************************************************
   SUBROUTINE dbcsr_complete_redistribute(matrix, redist)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      TYPE(dbcsr_type), INTENT(INOUT)                    :: redist

      INTEGER, DIMENSION(:), POINTER                     :: cbs_in, cbs_out, rbs_in, rbs_out
      LOGICAL                                            :: same_blocking
      TYPE(dbm_type)                                     :: mat_full

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_complete_redistribute_prv(matrix%dbcsr, redist%dbcsr)
      ELSE
         IF (matrix%matrix_type /= dbcsr_type_no_symmetry .AND. &
             redist%matrix_type == dbcsr_type_no_symmetry) THEN
            CPABORT("Can not redistribute a symmetric matrix into a non-symmetric one")
         END IF

         IF (matrix%matrix_type /= dbcsr_type_no_symmetry .AND. &
             redist%matrix_type /= dbcsr_type_no_symmetry) THEN
            rbs_in => dbm_get_row_block_sizes(matrix%dbm)
            cbs_in => dbm_get_col_block_sizes(matrix%dbm)
            rbs_out => dbm_get_row_block_sizes(redist%dbm)
            cbs_out => dbm_get_col_block_sizes(redist%dbm)
            same_blocking = (SIZE(rbs_in) == SIZE(rbs_out)) .AND. (SIZE(cbs_in) == SIZE(cbs_out))
            IF (same_blocking) same_blocking = ALL(rbs_in == rbs_out) .AND. ALL(cbs_in == cbs_out)
            IF (same_blocking) THEN
               CALL dbm_redistribute(matrix%dbm, redist%dbm)
            ELSE
               CALL dbm_create_from_template(mat_full, name=dbm_get_name(matrix%dbm), &
                                             template=matrix%dbm)
               CALL dbm_desymmetrize(matrix%dbm, matrix%matrix_type, mat_full)
               CALL dbm_redistribute(mat_full, redist%dbm)
               CALL dbm_release(mat_full)
               CALL dbm_drop_lower_triangle(redist%dbm)
            END IF
         ELSE
            CALL dbm_redistribute(matrix%dbm, redist%dbm)
            IF (redist%matrix_type /= dbcsr_type_no_symmetry) THEN
               CALL dbm_drop_lower_triangle(redist%dbm)
            END IF
         END IF
      END IF
   END SUBROUTINE dbcsr_complete_redistribute

! **************************************************************************************************
!> \brief ...
!> \param matrix_b ...
!> \param matrix_a ...
!> \param name ...
!> \param keep_sparsity ...
!> \param keep_imaginary ...
! **************************************************************************************************
   SUBROUTINE dbcsr_copy(matrix_b, matrix_a, name, keep_sparsity, keep_imaginary)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_b
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_a
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: name
      LOGICAL, INTENT(IN), OPTIONAL                      :: keep_sparsity, keep_imaginary

      CHARACTER                                          :: my_matrix_type
      LOGICAL                                            :: my_keep_sparsity

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_copy_prv(matrix_b%dbcsr, matrix_a%dbcsr, name=name, &
                             keep_sparsity=keep_sparsity, keep_imaginary=keep_imaginary)
      ELSE
         IF (PRESENT(name) .OR. PRESENT(keep_sparsity) .OR. PRESENT(keep_imaginary)) THEN
            CPABORT("Not yet implemented for DBM.")
         END IF
         my_keep_sparsity = .FALSE.
         IF (PRESENT(keep_sparsity)) my_keep_sparsity = keep_sparsity
         my_matrix_type = matrix_a%matrix_type
         CALL dbm_copy(matrix_b%dbm, matrix_a%dbm)
         IF (.NOT. my_keep_sparsity) matrix_b%matrix_type = my_matrix_type
      END IF
   END SUBROUTINE dbcsr_copy

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \param name ...
!> \param dist ...
!> \param matrix_type ...
!> \param row_blk_size ...
!> \param col_blk_size ...
!> \param reuse_arrays ...
!> \param mutable_work ...
! **************************************************************************************************
   SUBROUTINE dbcsr_create_new(matrix, name, dist, matrix_type, row_blk_size, col_blk_size, &
                               reuse_arrays, mutable_work)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      CHARACTER(LEN=*), INTENT(IN)                       :: name
      TYPE(dbcsr_distribution_type), INTENT(IN)          :: dist
      CHARACTER, INTENT(IN)                              :: matrix_type
      INTEGER, CONTIGUOUS, DIMENSION(:), INTENT(INOUT), &
         POINTER                                         :: row_blk_size, col_blk_size
      LOGICAL, INTENT(IN), OPTIONAL                      :: reuse_arrays, mutable_work

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_create_prv(matrix=matrix%dbcsr, name=name, dist=dist%dbcsr, &
                               matrix_type=matrix_type, row_blk_size=row_blk_size, &
                               col_blk_size=col_blk_size, nze=0, data_type=dbcsr_type_real_8, &
                               reuse_arrays=reuse_arrays, mutable_work=mutable_work)
      ELSE
         IF (matrix_type /= dbcsr_type_no_symmetry .AND. &
             matrix_type /= dbcsr_type_symmetric .AND. &
             matrix_type /= dbcsr_type_antisymmetric) THEN
            CPABORT("Invalid matrix_type: "//matrix_type)
         END IF
         matrix%matrix_type = matrix_type
         IF (PRESENT(reuse_arrays) .OR. PRESENT(mutable_work)) THEN
            CPABORT("Not yet implemented for DBM.")
         END IF
         CALL dbm_create(matrix=matrix%dbm, name=name, dist=dist%dbm, &
                         row_block_sizes=row_blk_size, col_block_sizes=col_blk_size)
      END IF
   END SUBROUTINE dbcsr_create_new

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \param name ...
!> \param template ...
!> \param dist ...
!> \param matrix_type ...
!> \param row_blk_size ...
!> \param col_blk_size ...
!> \param reuse_arrays ...
!> \param mutable_work ...
! **************************************************************************************************
   SUBROUTINE dbcsr_create_template(matrix, name, template, dist, matrix_type, &
                                    row_blk_size, col_blk_size, reuse_arrays, mutable_work)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: name
      TYPE(dbcsr_type), INTENT(IN)                       :: template
      TYPE(dbcsr_distribution_type), INTENT(IN), &
         OPTIONAL                                        :: dist
      CHARACTER, INTENT(IN), OPTIONAL                    :: matrix_type
      INTEGER, CONTIGUOUS, DIMENSION(:), INTENT(INOUT), &
         OPTIONAL, POINTER                               :: row_blk_size, col_blk_size
      LOGICAL, INTENT(IN), OPTIONAL                      :: reuse_arrays, mutable_work

      CHARACTER                                          :: my_matrix_type

      IF (USE_DBCSR_BACKEND) THEN
         IF (PRESENT(dist)) THEN
            CALL dbcsr_create_prv(matrix=matrix%dbcsr, name=name, template=template%dbcsr, &
                                  dist=dist%dbcsr, matrix_type=matrix_type, &
                                  row_blk_size=row_blk_size, col_blk_size=col_blk_size, &
                                  nze=0, data_type=dbcsr_type_real_8, reuse_arrays=reuse_arrays, &
                                  mutable_work=mutable_work)
         ELSE
            CALL dbcsr_create_prv(matrix=matrix%dbcsr, name=name, template=template%dbcsr, &
                                  matrix_type=matrix_type, &
                                  row_blk_size=row_blk_size, col_blk_size=col_blk_size, &
                                  nze=0, data_type=dbcsr_type_real_8, reuse_arrays=reuse_arrays, &
                                  mutable_work=mutable_work)
         END IF
      ELSE
         IF (PRESENT(matrix_type)) THEN
            IF (matrix_type /= dbcsr_type_no_symmetry .AND. &
                matrix_type /= dbcsr_type_symmetric .AND. &
                matrix_type /= dbcsr_type_antisymmetric) THEN
               CPABORT("Invalid matrix_type: "//matrix_type)
            END IF
            my_matrix_type = matrix_type
         ELSE
            my_matrix_type = template%matrix_type
         END IF
         matrix%matrix_type = my_matrix_type
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_create_template

! **************************************************************************************************
!> \brief ...
!> \param matrix_a ...
!> \param matrix_b ...
! **************************************************************************************************
   SUBROUTINE dbcsr_desymmetrize(matrix_a, matrix_b)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_a
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_b

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_desymmetrize_prv(matrix_a%dbcsr, matrix_b%dbcsr)
      ELSE
         CALL dbm_desymmetrize(matrix_a%dbm, matrix_a%matrix_type, matrix_b%dbm)
         matrix_b%matrix_type = dbcsr_type_no_symmetry
      END IF
   END SUBROUTINE dbcsr_desymmetrize

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
! **************************************************************************************************
   SUBROUTINE dbcsr_distribute(matrix)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_distribute_prv(matrix%dbcsr)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_distribute

! **************************************************************************************************
!> \brief ...
!> \param dist ...
!> \param row_dist ...
!> \param col_dist ...
!> \param nrows ...
!> \param ncols ...
!> \param has_threads ...
!> \param group ...
!> \param mynode ...
!> \param numnodes ...
!> \param nprows ...
!> \param npcols ...
!> \param myprow ...
!> \param mypcol ...
!> \param pgrid ...
!> \param subgroups_defined ...
!> \param prow_group ...
!> \param pcol_group ...
! **************************************************************************************************
   SUBROUTINE dbcsr_distribution_get(dist, row_dist, col_dist, nrows, ncols, has_threads, &
                                     group, mynode, numnodes, nprows, npcols, myprow, mypcol, &
                                     pgrid, subgroups_defined, prow_group, pcol_group)
      TYPE(dbcsr_distribution_type), INTENT(IN)          :: dist
      INTEGER, DIMENSION(:), OPTIONAL, POINTER           :: row_dist, col_dist
      INTEGER, INTENT(OUT), OPTIONAL                     :: nrows, ncols
      LOGICAL, INTENT(OUT), OPTIONAL                     :: has_threads
      INTEGER, INTENT(OUT), OPTIONAL                     :: group, mynode, numnodes, nprows, npcols, &
                                                            myprow, mypcol
      INTEGER, DIMENSION(:, :), OPTIONAL, POINTER        :: pgrid
      LOGICAL, INTENT(OUT), OPTIONAL                     :: subgroups_defined
      INTEGER, INTENT(OUT), OPTIONAL                     :: prow_group, pcol_group

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_distribution_get_prv(dist%dbcsr, row_dist, col_dist, nrows, ncols, has_threads, &
                                         group, mynode, numnodes, nprows, npcols, myprow, mypcol, &
                                         pgrid, subgroups_defined, prow_group, pcol_group)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_distribution_get

! **************************************************************************************************
!> \brief ...
!> \param dist ...
! **************************************************************************************************
   SUBROUTINE dbcsr_distribution_hold(dist)
      TYPE(dbcsr_distribution_type)                      :: dist

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_distribution_hold_prv(dist%dbcsr)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_distribution_hold

! **************************************************************************************************
!> \brief ...
!> \param dist ...
!> \param template ...
!> \param group ...
!> \param pgrid ...
!> \param row_dist ...
!> \param col_dist ...
!> \param reuse_arrays ...
! **************************************************************************************************
   SUBROUTINE dbcsr_distribution_new(dist, template, group, pgrid, row_dist, col_dist, reuse_arrays)
      TYPE(dbcsr_distribution_type), INTENT(OUT)         :: dist
      TYPE(dbcsr_distribution_type), INTENT(IN), &
         OPTIONAL                                        :: template
      INTEGER, INTENT(IN), OPTIONAL                      :: group
      INTEGER, DIMENSION(:, :), OPTIONAL, POINTER        :: pgrid
      INTEGER, CONTIGUOUS, DIMENSION(:), INTENT(INOUT), &
         POINTER                                         :: row_dist, col_dist
      LOGICAL, INTENT(IN), OPTIONAL                      :: reuse_arrays

      TYPE(mp_comm_type)                                 :: mp_comm

      IF (USE_DBCSR_BACKEND) THEN
         IF (PRESENT(template)) THEN
            CALL dbcsr_distribution_new_prv(dist%dbcsr, template%dbcsr, group, pgrid, &
                                            row_dist, col_dist, reuse_arrays)
         ELSE
            CALL dbcsr_distribution_new_prv(dist%dbcsr, group=group, pgrid=pgrid, &
                                            row_dist=row_dist, col_dist=col_dist, &
                                            reuse_arrays=reuse_arrays)
         END IF
      ELSE
         IF (.NOT. PRESENT(group)) THEN
            CPABORT("Not yet implemented for DBM.")
         END IF
         CALL mp_comm%set_handle(group)
         CALL dbm_distribution_new(dist%dbm, mp_comm, row_dist_block=row_dist, col_dist_block=col_dist)
      END IF
   END SUBROUTINE dbcsr_distribution_new

! **************************************************************************************************
!> \brief ...
!> \param dist ...
! **************************************************************************************************
   SUBROUTINE dbcsr_distribution_release(dist)
      TYPE(dbcsr_distribution_type)                      :: dist

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_distribution_release_prv(dist%dbcsr)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_distribution_release

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \param eps ...
! **************************************************************************************************
   SUBROUTINE dbcsr_filter(matrix, eps)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      REAL(dp), INTENT(IN)                               :: eps

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_filter_prv(matrix%dbcsr, eps)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_filter

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
! **************************************************************************************************
   SUBROUTINE dbcsr_finalize(matrix)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_finalize_prv(matrix%dbcsr)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_finalize

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \param row ...
!> \param col ...
!> \param block ...
!> \param found ...
!> \param row_size ...
!> \param col_size ...
! **************************************************************************************************
   SUBROUTINE dbcsr_get_block_p(matrix, row, col, block, found, row_size, col_size)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      INTEGER, INTENT(IN)                                :: row, col
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      LOGICAL, INTENT(OUT)                               :: found
      INTEGER, INTENT(OUT), OPTIONAL                     :: row_size, col_size

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_get_block_p_prv(matrix%dbcsr, row, col, block, found, row_size, col_size)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_get_block_p

! **************************************************************************************************
!> \brief Like dbcsr_get_block_p() but with matrix being INTENT(IN).
!>        When invoking this routine, the caller promises not to modify the returned block.
!> \param matrix ...
!> \param row ...
!> \param col ...
!> \param block ...
!> \param found ...
!> \param row_size ...
!> \param col_size ...
! **************************************************************************************************
   SUBROUTINE dbcsr_get_readonly_block_p(matrix, row, col, block, found, row_size, col_size)
      TYPE(dbcsr_type), INTENT(IN), TARGET               :: matrix
      INTEGER, INTENT(IN)                                :: row, col
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      LOGICAL, INTENT(OUT)                               :: found
      INTEGER, INTENT(OUT), OPTIONAL                     :: row_size, col_size

      TYPE(dbcsr_type), POINTER                          :: matrix_p

      MARK_USED(matrix)
      MARK_USED(row)
      MARK_USED(col)
      MARK_USED(block)
      MARK_USED(found)
      MARK_USED(row_size)
      MARK_USED(col_size)
      IF (USE_DBCSR_BACKEND) THEN
         matrix_p => matrix ! Hacky workaround to shake the INTENT(IN).
         CALL dbcsr_get_block_p_prv(matrix_p%dbcsr, row, col, block, found, row_size, col_size)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_get_readonly_block_p

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \return ...
! **************************************************************************************************
   FUNCTION dbcsr_get_data_size(matrix) RESULT(data_size)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      INTEGER                                            :: data_size

      IF (USE_DBCSR_BACKEND) THEN
         data_size = dbcsr_get_data_size_prv(matrix%dbcsr)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END FUNCTION dbcsr_get_data_size

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \param nblkrows_total ...
!> \param nblkcols_total ...
!> \param nfullrows_total ...
!> \param nfullcols_total ...
!> \param nblkrows_local ...
!> \param nblkcols_local ...
!> \param nfullrows_local ...
!> \param nfullcols_local ...
!> \param my_prow ...
!> \param my_pcol ...
!> \param local_rows ...
!> \param local_cols ...
!> \param proc_row_dist ...
!> \param proc_col_dist ...
!> \param row_blk_size ...
!> \param col_blk_size ...
!> \param row_blk_offset ...
!> \param col_blk_offset ...
!> \param distribution ...
!> \param name ...
!> \param matrix_type ...
!> \param group ...
! **************************************************************************************************
   SUBROUTINE dbcsr_get_info(matrix, nblkrows_total, nblkcols_total, &
                             nfullrows_total, nfullcols_total, nblkrows_local, nblkcols_local, &
                             nfullrows_local, nfullcols_local, my_prow, my_pcol, &
                             local_rows, local_cols, proc_row_dist, proc_col_dist, &
                             row_blk_size, col_blk_size, row_blk_offset, col_blk_offset, &
                             distribution, name, matrix_type, group)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      INTEGER, INTENT(OUT), OPTIONAL :: nblkrows_total, nblkcols_total, nfullrows_total, &
         nfullcols_total, nblkrows_local, nblkcols_local, nfullrows_local, nfullcols_local, &
         my_prow, my_pcol
      INTEGER, DIMENSION(:), OPTIONAL, POINTER :: local_rows, local_cols, proc_row_dist, &
         proc_col_dist, row_blk_size, col_blk_size, row_blk_offset, col_blk_offset
      TYPE(dbcsr_distribution_type), INTENT(OUT), &
         OPTIONAL                                        :: distribution
      CHARACTER(LEN=*), INTENT(OUT), OPTIONAL            :: name
      CHARACTER, INTENT(OUT), OPTIONAL                   :: matrix_type
      TYPE(mp_comm_type), INTENT(OUT), OPTIONAL          :: group

      INTEGER                                            :: group_handle
      TYPE(dbcsr_distribution_type_prv)                  :: my_distribution

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_get_info_prv(matrix=matrix%dbcsr, &
                                 nblkrows_total=nblkrows_total, &
                                 nblkcols_total=nblkcols_total, &
                                 nfullrows_total=nfullrows_total, &
                                 nfullcols_total=nfullcols_total, &
                                 nblkrows_local=nblkrows_local, &
                                 nblkcols_local=nblkcols_local, &
                                 nfullrows_local=nfullrows_local, &
                                 nfullcols_local=nfullcols_local, &
                                 my_prow=my_prow, &
                                 my_pcol=my_pcol, &
                                 local_rows=local_rows, &
                                 local_cols=local_cols, &
                                 proc_row_dist=proc_row_dist, &
                                 proc_col_dist=proc_col_dist, &
                                 row_blk_size=row_blk_size, &
                                 col_blk_size=col_blk_size, &
                                 row_blk_offset=row_blk_offset, &
                                 col_blk_offset=col_blk_offset, &
                                 distribution=my_distribution, &
                                 name=name, &
                                 matrix_type=matrix_type, &
                                 group=group_handle)

         IF (PRESENT(distribution)) distribution%dbcsr = my_distribution
         IF (PRESENT(group)) CALL group%set_handle(group_handle)
      ELSE
         IF (PRESENT(matrix_type)) matrix_type = matrix%matrix_type
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_get_info

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \return ...
! **************************************************************************************************
   FUNCTION dbcsr_get_matrix_type(matrix) RESULT(matrix_type)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      CHARACTER                                          :: matrix_type

      IF (USE_DBCSR_BACKEND) THEN
         matrix_type = dbcsr_get_matrix_type_prv(matrix%dbcsr)
      ELSE
         matrix_type = matrix%matrix_type
      END IF
   END FUNCTION dbcsr_get_matrix_type

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \return ...
! **************************************************************************************************
   FUNCTION dbcsr_get_num_blocks(matrix) RESULT(num_blocks)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      INTEGER                                            :: num_blocks

      IF (USE_DBCSR_BACKEND) THEN
         num_blocks = dbcsr_get_num_blocks_prv(matrix%dbcsr)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END FUNCTION dbcsr_get_num_blocks

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \return ...
! **************************************************************************************************
   FUNCTION dbcsr_get_occupation(matrix) RESULT(occupation)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      REAL(KIND=dp)                                      :: occupation

      INTEGER                                            :: nfullcols, nfullrows
      INTEGER(KIND=int_8)                                :: denom, nze_global
      INTEGER, DIMENSION(:), POINTER                     :: col_blk_size, row_blk_size

      IF (USE_DBCSR_BACKEND) THEN
         occupation = dbcsr_get_occupation_prv(matrix%dbcsr)
      ELSE
         row_blk_size => dbm_get_row_block_sizes(matrix%dbm)
         col_blk_size => dbm_get_col_block_sizes(matrix%dbm)
         nfullrows = SUM(row_blk_size)
         nfullcols = SUM(col_blk_size)
         nze_global = INT(dbm_get_nze(matrix%dbm), KIND=int_8)
         ! TODO: CALL group%sum(nze_global) once DBM exposes communicator.
         CPABORT("Not yet implemented for DBM.")
         IF (nfullrows == 0 .OR. nfullcols == 0) THEN
            occupation = 0.0_dp
         ELSE IF (matrix%matrix_type /= dbcsr_type_no_symmetry) THEN
            denom = INT(nfullrows, KIND=int_8)*INT(nfullrows + 1, KIND=int_8) + &
                    SUM(INT(row_blk_size, KIND=int_8)*INT(row_blk_size - 1, KIND=int_8))
            IF (2_int_8*nze_global == denom) THEN
               occupation = 1.0_dp
            ELSE
               occupation = 2.0_dp*REAL(nze_global, dp)/REAL(denom, dp)
            END IF
         ELSE
            occupation = REAL(nze_global, dp)/(REAL(nfullrows, dp)*REAL(nfullcols, dp))
         END IF
      END IF
   END FUNCTION dbcsr_get_occupation

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \param row ...
!> \param column ...
!> \param processor ...
! **************************************************************************************************
   SUBROUTINE dbcsr_get_stored_coordinates(matrix, row, column, processor)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      INTEGER, INTENT(IN)                                :: row, column
      INTEGER, INTENT(OUT)                               :: processor

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_get_stored_coordinates_prv(matrix%dbcsr, row, column, processor)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_get_stored_coordinates

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \return ...
! **************************************************************************************************
   FUNCTION dbcsr_has_symmetry(matrix) RESULT(has_symmetry)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      LOGICAL                                            :: has_symmetry

      IF (USE_DBCSR_BACKEND) THEN
         has_symmetry = dbcsr_has_symmetry_prv(matrix%dbcsr)
      ELSE
         has_symmetry = (matrix%matrix_type /= dbcsr_type_no_symmetry)
      END IF
   END FUNCTION dbcsr_has_symmetry

! **************************************************************************************************
!> \brief ...
!> \param iterator ...
!> \return ...
! **************************************************************************************************
   FUNCTION dbcsr_iterator_blocks_left(iterator) RESULT(blocks_left)
      TYPE(dbcsr_iterator_type), INTENT(IN)              :: iterator
      LOGICAL                                            :: blocks_left

      IF (USE_DBCSR_BACKEND) THEN
         blocks_left = dbcsr_iterator_blocks_left_prv(iterator%dbcsr)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END FUNCTION dbcsr_iterator_blocks_left

! **************************************************************************************************
!> \brief ...
!> \param iterator ...
!> \param row ...
!> \param column ...
!> \param block ...
!> \param block_number_argument_has_been_removed ...
!> \param row_size ...
!> \param col_size ...
!> \param row_offset ...
!> \param col_offset ...
!> \param transposed ...
! **************************************************************************************************
   SUBROUTINE dbcsr_iterator_next_block(iterator, row, column, block, &
                                        block_number_argument_has_been_removed, &
                                        row_size, col_size, &
                                        row_offset, col_offset, transposed)
      TYPE(dbcsr_iterator_type), INTENT(INOUT)           :: iterator
      INTEGER, INTENT(OUT), OPTIONAL                     :: row, column
      REAL(KIND=dp), DIMENSION(:, :), OPTIONAL, POINTER  :: block
      LOGICAL, OPTIONAL :: block_number_argument_has_been_removed
      INTEGER, INTENT(OUT), OPTIONAL                     :: row_size, col_size, row_offset, &
                                                            col_offset
      LOGICAL, INTENT(OUT), OPTIONAL                     :: transposed

      INTEGER                                            :: my_column, my_row
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: my_block

      CPASSERT(.NOT. PRESENT(block_number_argument_has_been_removed))

      IF (USE_DBCSR_BACKEND) THEN
         IF (PRESENT(transposed)) THEN
            CALL dbcsr_iterator_next_block_prv(iterator%dbcsr, row=my_row, column=my_column, &
                                               block=my_block, row_size=row_size, col_size=col_size, &
                                               row_offset=row_offset, col_offset=col_offset, &
                                               transposed=transposed)
         ELSE
            CALL dbcsr_iterator_next_block_prv(iterator%dbcsr, row=my_row, column=my_column, &
                                               block=my_block, row_size=row_size, col_size=col_size, &
                                               row_offset=row_offset, col_offset=col_offset)
         END IF
         IF (PRESENT(block)) block => my_block
         IF (PRESENT(row)) row = my_row
         IF (PRESENT(column)) column = my_column
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_iterator_next_block

! **************************************************************************************************
!> \brief ...
!> \param iterator ...
!> \param matrix ...
!> \param dynamic ...
!> \param dynamic_byrows ...
! **************************************************************************************************
   SUBROUTINE dbcsr_iterator_start(iterator, matrix, dynamic, dynamic_byrows)
      TYPE(dbcsr_iterator_type), INTENT(OUT)             :: iterator
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      LOGICAL, INTENT(IN), OPTIONAL                      :: dynamic, dynamic_byrows

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_iterator_start_prv(iterator%dbcsr, matrix%dbcsr, &
                                       dynamic=dynamic, dynamic_byrows=dynamic_byrows)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_iterator_start

! **************************************************************************************************
!> \brief Like dbcsr_iterator_start() but with matrix being INTENT(IN).
!>        When invoking this routine, the caller promises not to modify the returned blocks.
!> \param iterator ...
!> \param matrix ...
!> \param dynamic ...
!> \param dynamic_byrows ...
! **************************************************************************************************
   SUBROUTINE dbcsr_iterator_readonly_start(iterator, matrix, dynamic, dynamic_byrows)
      TYPE(dbcsr_iterator_type), INTENT(OUT)             :: iterator
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      LOGICAL, INTENT(IN), OPTIONAL                      :: dynamic, dynamic_byrows

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_iterator_start_prv(iterator%dbcsr, matrix%dbcsr, &
                                       dynamic=dynamic, dynamic_byrows=dynamic_byrows, &
                                       read_only=.TRUE.)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_iterator_readonly_start

! **************************************************************************************************
!> \brief ...
!> \param iterator ...
! **************************************************************************************************
   SUBROUTINE dbcsr_iterator_stop(iterator)
      TYPE(dbcsr_iterator_type), INTENT(INOUT)           :: iterator

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_iterator_stop_prv(iterator%dbcsr)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_iterator_stop

! **************************************************************************************************
!> \brief ...
!> \param dist ...
! **************************************************************************************************
   SUBROUTINE dbcsr_mp_grid_setup(dist)
      TYPE(dbcsr_distribution_type), INTENT(INOUT)       :: dist

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_mp_grid_setup_prv(dist%dbcsr)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_mp_grid_setup

! **************************************************************************************************
!> \brief ...
!> \param transa ...
!> \param transb ...
!> \param alpha ...
!> \param matrix_a ...
!> \param matrix_b ...
!> \param beta ...
!> \param matrix_c ...
!> \param first_row ...
!> \param last_row ...
!> \param first_column ...
!> \param last_column ...
!> \param first_k ...
!> \param last_k ...
!> \param retain_sparsity ...
!> \param filter_eps ...
!> \param flop ...
! **************************************************************************************************
   SUBROUTINE dbcsr_multiply(transa, transb, alpha, matrix_a, matrix_b, beta, &
                             matrix_c, first_row, last_row, &
                             first_column, last_column, first_k, last_k, &
                             retain_sparsity, filter_eps, flop)
      CHARACTER(LEN=1), INTENT(IN)                       :: transa, transb
      REAL(KIND=dp), INTENT(IN)                          :: alpha
      TYPE(dbcsr_type), INTENT(IN), TARGET               :: matrix_a, matrix_b
      REAL(KIND=dp), INTENT(IN)                          :: beta
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_c
      INTEGER, INTENT(IN), OPTIONAL                      :: first_row, last_row, first_column, &
                                                            last_column, first_k, last_k
      LOGICAL, INTENT(IN), OPTIONAL                      :: retain_sparsity
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: filter_eps
      INTEGER(int_8), INTENT(OUT), OPTIONAL              :: flop

      LOGICAL                                            :: my_retain_sparsity, my_transa, my_transb
      TYPE(dbm_type), POINTER                            :: mat_a_p, mat_b_p
      TYPE(dbm_type), TARGET                             :: mat_a_full, mat_b_full

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_multiply_prv(transa, transb, alpha, matrix_a%dbcsr, matrix_b%dbcsr, beta, &
                                 matrix_c%dbcsr, first_row, last_row, first_column, last_column, &
                                 first_k, last_k, retain_sparsity, filter_eps=filter_eps, flop=flop)
      ELSE
         IF (PRESENT(first_row) .OR. PRESENT(last_row) .OR. &
             PRESENT(first_column) .OR. PRESENT(last_column) .OR. &
             PRESENT(first_k) .OR. PRESENT(last_k)) THEN
            CPABORT("Not yet implemented for DBM.")
         END IF

         SELECT CASE (transa)
         CASE ('N', 'n')
            my_transa = .FALSE.
         CASE ('T', 't')
            my_transa = .TRUE.
         CASE DEFAULT
            CPABORT("Invalid transa: "//transa)
         END SELECT

         SELECT CASE (transb)
         CASE ('N', 'n')
            my_transb = .FALSE.
         CASE ('T', 't')
            my_transb = .TRUE.
         CASE DEFAULT
            CPABORT("Invalid transb: "//transb)
         END SELECT

         IF (matrix_a%matrix_type /= dbcsr_type_no_symmetry) THEN
            CALL dbm_create_from_template(mat_a_full, name=dbm_get_name(matrix_a%dbm), &
                                          template=matrix_a%dbm)
            CALL dbm_desymmetrize(matrix_a%dbm, matrix_a%matrix_type, mat_a_full)
            mat_a_p => mat_a_full
         ELSE
            mat_a_p => matrix_a%dbm
         END IF

         IF (matrix_b%matrix_type /= dbcsr_type_no_symmetry) THEN
            CALL dbm_create_from_template(mat_b_full, name=dbm_get_name(matrix_b%dbm), &
                                          template=matrix_b%dbm)
            CALL dbm_desymmetrize(matrix_b%dbm, matrix_b%matrix_type, mat_b_full)
            mat_b_p => mat_b_full
         ELSE
            mat_b_p => matrix_b%dbm
         END IF

         CALL dbm_multiply(transa=my_transa, transb=my_transb, &
                           alpha=alpha, matrix_a=mat_a_p, matrix_b=mat_b_p, &
                           beta=beta, matrix_c=matrix_c%dbm, &
                           retain_sparsity=retain_sparsity, filter_eps=filter_eps, flop=flop)

         IF (matrix_a%matrix_type /= dbcsr_type_no_symmetry) CALL dbm_release(mat_a_full)
         IF (matrix_b%matrix_type /= dbcsr_type_no_symmetry) CALL dbm_release(mat_b_full)

         my_retain_sparsity = .FALSE.
         IF (PRESENT(retain_sparsity)) my_retain_sparsity = retain_sparsity
         IF (matrix_c%matrix_type /= dbcsr_type_no_symmetry .AND. .NOT. my_retain_sparsity) THEN
            CALL dbm_drop_lower_triangle(matrix_c%dbm)
         END IF
      END IF
   END SUBROUTINE dbcsr_multiply

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \param row ...
!> \param col ...
!> \param block ...
!> \param summation ...
! **************************************************************************************************
   SUBROUTINE dbcsr_put_block(matrix, row, col, block, summation)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      INTEGER, INTENT(IN)                                :: row, col
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: block
      LOGICAL, INTENT(IN), OPTIONAL                      :: summation

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_put_block_prv(matrix%dbcsr, row, col, block, summation=summation)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_put_block

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
! **************************************************************************************************
   SUBROUTINE dbcsr_release(matrix)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_release_prv(matrix%dbcsr)
      ELSE
         CALL dbm_release(matrix%dbm)
         matrix%matrix_type = dbcsr_type_no_symmetry
      END IF
   END SUBROUTINE dbcsr_release

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
! **************************************************************************************************
   SUBROUTINE dbcsr_replicate_all(matrix)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_replicate_all_prv(matrix%dbcsr)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_replicate_all

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \param rows ...
!> \param cols ...
! **************************************************************************************************
   SUBROUTINE dbcsr_reserve_blocks(matrix, rows, cols)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      INTEGER, DIMENSION(:), INTENT(IN)                  :: rows, cols

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_reserve_blocks_prv(matrix%dbcsr, rows, cols)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_reserve_blocks

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \param alpha_scalar ...
! **************************************************************************************************
   SUBROUTINE dbcsr_scale(matrix, alpha_scalar)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      REAL(KIND=dp), INTENT(IN)                          :: alpha_scalar

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_scale_prv(matrix%dbcsr, alpha_scalar)
      ELSE
         CALL dbm_scale(matrix%dbm, alpha_scalar)
      END IF
   END SUBROUTINE dbcsr_scale

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \param alpha ...
! **************************************************************************************************
   SUBROUTINE dbcsr_set(matrix, alpha)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      REAL(KIND=dp), INTENT(IN)                          :: alpha

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_set_prv(matrix%dbcsr, alpha)
      ELSE
         IF (alpha == 0.0_dp) THEN
            CALL dbm_zero(matrix%dbm)
         ELSE
            CPABORT("Not yet implemented for DBM.")
         END IF
      END IF
   END SUBROUTINE dbcsr_set

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
! **************************************************************************************************
   SUBROUTINE dbcsr_sum_replicated(matrix)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_sum_replicated_prv(matrix%dbcsr)
      ELSE
         CPABORT("Not yet implemented for DBM.")
      END IF
   END SUBROUTINE dbcsr_sum_replicated

! **************************************************************************************************
!> \brief ...
!> \param transposed ...
!> \param normal ...
!> \param shallow_data_copy ...
!> \param transpose_distribution ...
!> \param use_distribution ...
! **************************************************************************************************
   SUBROUTINE dbcsr_transposed(transposed, normal, shallow_data_copy, transpose_distribution, &
                               use_distribution)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: transposed
      TYPE(dbcsr_type), INTENT(IN)                       :: normal
      LOGICAL, INTENT(IN), OPTIONAL                      :: shallow_data_copy, transpose_distribution
      TYPE(dbcsr_distribution_type), INTENT(IN), &
         OPTIONAL                                        :: use_distribution

      INTEGER                                            :: col, row
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_blk_size, row_blk_size
      LOGICAL                                            :: is_antisymmetric
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbm_iterator)                                 :: iter

      IF (USE_DBCSR_BACKEND) THEN
         IF (PRESENT(use_distribution)) THEN
            CALL dbcsr_transposed_prv(transposed%dbcsr, normal%dbcsr, &
                                      shallow_data_copy=shallow_data_copy, &
                                      transpose_distribution=transpose_distribution, &
                                      use_distribution=use_distribution%dbcsr)
         ELSE
            CALL dbcsr_transposed_prv(transposed%dbcsr, normal%dbcsr, &
                                      shallow_data_copy=shallow_data_copy, &
                                      transpose_distribution=transpose_distribution)
         END IF
      ELSE
         IF (normal%matrix_type /= dbcsr_type_no_symmetry) THEN
            IF (PRESENT(transpose_distribution)) THEN
               CPASSERT(.NOT. transpose_distribution)
            END IF
            IF (PRESENT(use_distribution)) THEN
               row_blk_size => dbm_get_row_block_sizes(normal%dbm)
               col_blk_size => dbm_get_col_block_sizes(normal%dbm)
               CALL dbm_release(transposed%dbm)
               CALL dbm_create(transposed%dbm, name=dbm_get_name(normal%dbm), &
                               dist=use_distribution%dbm, &
                               row_block_sizes=row_blk_size, col_block_sizes=col_blk_size)
               CALL dbm_redistribute(normal%dbm, transposed%dbm)
            ELSE IF (dbm_distribution_is_same(dbm_get_distribution(transposed%dbm), &
                                              dbm_get_distribution(normal%dbm))) THEN
               CALL dbm_copy(transposed%dbm, normal%dbm)
            ELSE
               CALL dbm_redistribute(normal%dbm, transposed%dbm)
            END IF
            transposed%matrix_type = normal%matrix_type
            is_antisymmetric = (normal%matrix_type == dbcsr_type_antisymmetric)
!$OMP PARALLEL DEFAULT(NONE) SHARED(transposed, is_antisymmetric) PRIVATE(iter, row, col, block)
            CALL dbm_iterator_start(iter, transposed%dbm)
            DO WHILE (dbm_iterator_blocks_left(iter))
               CALL dbm_iterator_next_block(iter, row, col, block)
               IF (row == col) THEN
                  block(:, :) = TRANSPOSE(block(:, :))
               ELSE IF (is_antisymmetric) THEN
                  block(:, :) = -block(:, :)
               END IF
            END DO
            CALL dbm_iterator_stop(iter)
!$OMP END PARALLEL
         ELSE
            transposed%matrix_type = dbcsr_type_no_symmetry
            CPABORT("Not yet implemented for DBM.")
         END IF
      END IF
   END SUBROUTINE dbcsr_transposed

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \return ...
! **************************************************************************************************
   FUNCTION dbcsr_valid_index(matrix) RESULT(valid_index)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      LOGICAL                                            :: valid_index

      IF (USE_DBCSR_BACKEND) THEN
         valid_index = dbcsr_valid_index_prv(matrix%dbcsr)
      ELSE
         valid_index = .TRUE. ! Does not apply to DBM.
      END IF
   END FUNCTION dbcsr_valid_index

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \param verbosity ...
!> \param local ...
! **************************************************************************************************
   SUBROUTINE dbcsr_verify_matrix(matrix, verbosity, local)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      INTEGER, INTENT(IN), OPTIONAL                      :: verbosity
      LOGICAL, INTENT(IN), OPTIONAL                      :: local

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_verify_matrix_prv(matrix%dbcsr, verbosity, local)
      ELSE
         ! Does not apply to DBM.
      END IF
   END SUBROUTINE dbcsr_verify_matrix

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \param nblks_guess ...
!> \param sizedata_guess ...
!> \param n ...
!> \param work_mutable ...
! **************************************************************************************************
   SUBROUTINE dbcsr_work_create(matrix, nblks_guess, sizedata_guess, n, work_mutable)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      INTEGER, INTENT(IN), OPTIONAL                      :: nblks_guess, sizedata_guess, n
      LOGICAL, INTENT(IN), OPTIONAL                      :: work_mutable

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_work_create_prv(matrix%dbcsr, nblks_guess, sizedata_guess, n, work_mutable)
      ELSE
         ! Does not apply to DBM.
      END IF
   END SUBROUTINE dbcsr_work_create

! **************************************************************************************************
!> \brief ...
!> \param matrix_a ...
!> \param matrix_b ...
!> \param RESULT ...
! **************************************************************************************************
   SUBROUTINE dbcsr_dot_threadsafe(matrix_a, matrix_b, RESULT)
      TYPE(dbcsr_type), INTENT(IN), TARGET               :: matrix_a, matrix_b
      REAL(KIND=dp), INTENT(INOUT)                       :: result

      INTEGER                                            :: i, j, row
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: local_cols, local_rows
      REAL(KIND=dp)                                      :: dot_diag
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block_a, block_b
      TYPE(dbcsr_type), POINTER                          :: matrix_a_p, matrix_b_p

      IF (USE_DBCSR_BACKEND) THEN
         CALL dbcsr_dot_prv(matrix_a%dbcsr, matrix_b%dbcsr, RESULT)
      ELSE
         IF ((matrix_a%matrix_type /= dbcsr_type_no_symmetry) .NEQV. &
             (matrix_b%matrix_type /= dbcsr_type_no_symmetry)) THEN
            CPABORT("Mismatched symmetry in dbcsr_dot_threadsafe")
         END IF
         ! TODO: CALL dbm_dot(matrix_a%dbm, matrix_b%dbm, RESULT) once implemented in DBM.
         CPABORT("Not yet implemented for DBM.")

         IF (matrix_a%matrix_type /= dbcsr_type_no_symmetry) THEN
            CALL dbm_get_local_rows(matrix_a%dbm, local_rows)
            CALL dbm_get_local_cols(matrix_a%dbm, local_cols)
            matrix_a_p => matrix_a ! Hacky workaround to shake the INTENT(IN).
            matrix_b_p => matrix_b
            dot_diag = 0.0_dp
            i = 1
            j = 1
            DO WHILE (i <= SIZE(local_rows) .AND. j <= SIZE(local_cols))
               IF (local_rows(i) < local_cols(j)) THEN
                  i = i + 1
               ELSE IF (local_rows(i) > local_cols(j)) THEN
                  j = j + 1
               ELSE
                  row = local_rows(i)
                  CALL dbm_get_block_p(matrix_a_p%dbm, row, row, block_a)
                  IF (ASSOCIATED(block_a)) THEN
                     CALL dbm_get_block_p(matrix_b_p%dbm, row, row, block_b)
                     IF (ASSOCIATED(block_b)) THEN
                        dot_diag = dot_diag + SUM(block_a*block_b)
                     END IF
                  END IF
                  i = i + 1
                  j = j + 1
               END IF
            END DO
            ! TODO: CALL group%sum(dot_diag) once DBM exposes communicator.
            RESULT = 2.0_dp*RESULT - dot_diag
         END IF
      END IF
   END SUBROUTINE dbcsr_dot_threadsafe

! **************************************************************************************************
!> \brief Desymmetrizes a symmetric or antisymmetric DBM matrix into matrix_b.
!> \param matrix_a ...
!> \param matrix_type ...
!> \param matrix_b ...
! **************************************************************************************************
   SUBROUTINE dbm_desymmetrize(matrix_a, matrix_type, matrix_b)
      TYPE(dbm_type), INTENT(IN)                         :: matrix_a
      CHARACTER, INTENT(IN)                              :: matrix_type
      TYPE(dbm_type), INTENT(INOUT)                      :: matrix_b

      INTEGER                                            :: col, row
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbm_iterator)                                 :: iter
      TYPE(dbm_type)                                     :: mat_tr

      IF (dbm_distribution_is_same(dbm_get_distribution(matrix_b), &
                                   dbm_get_distribution(matrix_a))) THEN
         CALL dbm_copy(matrix_b, matrix_a)
      ELSE
         CALL dbm_redistribute(matrix_a, matrix_b)
      END IF

      IF (matrix_type /= dbcsr_type_no_symmetry) THEN
         CALL dbm_create_from_template(mat_tr, name=dbm_get_name(matrix_b), template=matrix_b)
         ! TODO: CALL dbm_transposed(mat_tr, matrix_b) once implemented in DBM.
         CPABORT("Not yet implemented for DBM.")
!$OMP PARALLEL DEFAULT(NONE) SHARED(mat_tr) PRIVATE(iter, row, col, block)
         CALL dbm_iterator_start(iter, mat_tr)
         DO WHILE (dbm_iterator_blocks_left(iter))
            CALL dbm_iterator_next_block(iter, row, col, block)
            IF (row == col) block(:, :) = 0.0_dp
         END DO
         CALL dbm_iterator_stop(iter)
!$OMP END PARALLEL
         IF (matrix_type == dbcsr_type_symmetric) THEN
            CALL dbm_add(matrix_b, mat_tr)
         ELSE IF (matrix_type == dbcsr_type_antisymmetric) THEN
            CALL dbm_scale(mat_tr, -1.0_dp)
            CALL dbm_add(matrix_b, mat_tr)
         ELSE
            CPABORT("Invalid matrix_type")
         END IF
         CALL dbm_release(mat_tr)
      END IF
   END SUBROUTINE dbm_desymmetrize

! **************************************************************************************************
!> \brief Removes all lower-triangle blocks (row > col) from a DBM matrix.
!> \param matrix ...
! **************************************************************************************************
   SUBROUTINE dbm_drop_lower_triangle(matrix)
      TYPE(dbm_type), INTENT(INOUT)                      :: matrix

      INTEGER                                            :: col, nblks, row
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: cols, rows
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: dst_block, src_block
      TYPE(dbm_iterator)                                 :: iter
      TYPE(dbm_type)                                     :: tmp

      CALL dbm_create_from_template(tmp, name=dbm_get_name(matrix), template=matrix)

!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix, tmp) PRIVATE(iter, nblks, rows, cols, row, col, src_block, dst_block)
      CALL dbm_iterator_start(iter, matrix)
      ALLOCATE (rows(dbm_iterator_num_blocks(iter)), cols(dbm_iterator_num_blocks(iter)))
      nblks = 0
      DO WHILE (dbm_iterator_blocks_left(iter))
         CALL dbm_iterator_next_block(iter, row, col)
         IF (row <= col) THEN
            nblks = nblks + 1
            rows(nblks) = row
            cols(nblks) = col
         END IF
      END DO
      CALL dbm_iterator_stop(iter)

      CALL dbm_reserve_blocks(tmp, rows(1:nblks), cols(1:nblks))
      DEALLOCATE (rows, cols)

      CALL dbm_iterator_start(iter, matrix)
      DO WHILE (dbm_iterator_blocks_left(iter))
         CALL dbm_iterator_next_block(iter, row, col, src_block)
         IF (row <= col) THEN
            CALL dbm_get_block_p(tmp, row, col, dst_block)
            CPASSERT(ASSOCIATED(dst_block))
            dst_block(:, :) = src_block(:, :)
         END IF
      END DO
      CALL dbm_iterator_stop(iter)
!$OMP END PARALLEL

      CALL dbm_release(matrix)
      matrix = tmp
   END SUBROUTINE dbm_drop_lower_triangle

END MODULE cp_dbcsr_api
