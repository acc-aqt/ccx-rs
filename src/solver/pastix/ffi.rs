//! Hand-written declarations of the PaStiX 6.5.0 / spm 1.3.0 / Open MPI C API this crate
//! uses, and the safe types around them. Every name, signature, constant and layout was taken
//! from the installed headers (`pastix.h`, `pastix/api.h`, `pastix/order.h`, `spm.h`,
//! `spm/const.h`, `mpi.h`); the layouts are checked at compile time below.

use std::ffi::{c_char, c_int, c_void};
use std::mem::{offset_of, size_of};
use std::ptr;
use std::sync::OnceLock;

use crate::solver::{PIVOT_TOLERANCE, SolverError};

/// `pastix_int_t` and `spm_int_t`: neither `PASTIX_INT64` nor `SPM_INT64` is defined in the
/// installed `config.h`, so both are C `int`.
pub type Int = i32;

/// `MPI_Comm` in Open MPI: `struct ompi_communicator_t *`.
type Comm = *mut c_void;

/// `pastix_data_t`, opaque.
#[repr(C)]
struct PastixData {
    _private: [u8; 0],
}

/// Open MPI's `struct ompi_predefined_communicator_t`, opaque: only its address is used.
#[repr(C)]
struct PredefinedCommunicator {
    _private: [u8; 0],
}

/// `spmatrix_t`.
#[repr(C)]
#[allow(non_snake_case)]
struct SpmMatrix {
    mtxtype: c_int,
    flttype: c_int,
    fmttype: c_int,
    baseval: Int,
    gN: Int,
    n: Int,
    gnnz: Int,
    nnz: Int,
    gNexp: Int,
    nexp: Int,
    gnnzexp: Int,
    nnzexp: Int,
    dof: Int,
    dofs: *mut Int,
    layout: c_int,
    colptr: *mut Int,
    rowptr: *mut Int,
    loc2glob: *mut Int,
    values: *mut c_void,
    glob2loc: *mut Int,
    clustnum: c_int,
    clustnbr: c_int,
    comm: Comm,
    replicated: c_int,
}

/// `pastix_order_t`.
#[repr(C)]
struct Order {
    baseval: Int,
    vertnbr: Int,
    cblknbr: Int,
    permtab: *mut Int,
    peritab: *mut Int,
    rangtab: *mut Int,
    treetab: *mut Int,
    selevtx: *mut i8,
    sndenbr: Int,
    sndetab: *mut Int,
    peritab_exp: *mut Int,
}

// Sizes and offsets as the C compiler lays them out with the installed headers.
const _: () = {
    assert!(size_of::<SpmMatrix>() == 136);
    assert!(offset_of!(SpmMatrix, baseval) == 12);
    assert!(offset_of!(SpmMatrix, nnzexp) == 44);
    assert!(offset_of!(SpmMatrix, dofs) == 56);
    assert!(offset_of!(SpmMatrix, layout) == 64);
    assert!(offset_of!(SpmMatrix, colptr) == 72);
    assert!(offset_of!(SpmMatrix, values) == 96);
    assert!(offset_of!(SpmMatrix, comm) == 120);
    assert!(offset_of!(SpmMatrix, replicated) == 128);
    assert!(size_of::<Order>() == 80);
    assert!(offset_of!(Order, permtab) == 16);
    assert!(offset_of!(Order, sndenbr) == 56);
    assert!(offset_of!(Order, peritab_exp) == 72);
};

// pastix_iparm_t, pastix_dparm_t
const IPARM_SIZE: usize = 80;
const DPARM_SIZE: usize = 26;
const IPARM_VERBOSE: usize = 0;
const IPARM_NNZEROS: usize = 2;
const IPARM_ORDERING: usize = 8;
const IPARM_FACTORIZATION: usize = 43;
const IPARM_STATIC_PIVOTING: usize = 45;
const IPARM_SCHEDULER: usize = 55;
const IPARM_THREAD_NBR: usize = 56;
const DPARM_EPSILON_MAGN_CTRL: usize = 3;

const PASTIX_VERBOSE_NOT: Int = 0;
const PASTIX_ORDER_SCOTCH: Int = 0;
const PASTIX_ORDER_PERSONAL: Int = 2;
const PASTIX_FACT_LLT: Int = 3;
const PASTIX_SCHED_STATIC: Int = 1;
const PASTIX_SUCCESS: c_int = 0;

const SPM_SYMMETRIC: c_int = 112;
const SPM_DOUBLE: c_int = 3;
const SPM_CSC: c_int = 0;

const MPI_SUCCESS: c_int = 0;
const MPI_THREAD_MULTIPLE: c_int = 3;

unsafe extern "C" {
    fn pastixInitParam(iparm: *mut Int, dparm: *mut f64);
    fn pastixInitWithAffinity(
        pastix_data: *mut *mut PastixData,
        comm: Comm,
        iparm: *mut Int,
        dparm: *mut f64,
        bindtab: *const c_int,
    );
    fn pastixFinalize(pastix_data: *mut *mut PastixData);
    fn pastix_subtask_order(
        pastix_data: *mut PastixData,
        spm: *const SpmMatrix,
        myorder: *mut Order,
    ) -> c_int;
    fn pastix_subtask_symbfact(pastix_data: *mut PastixData) -> c_int;
    fn pastix_subtask_reordering(pastix_data: *mut PastixData) -> c_int;
    fn pastix_subtask_blend(pastix_data: *mut PastixData) -> c_int;
    fn pastix_task_numfact(pastix_data: *mut PastixData, spm: *mut SpmMatrix) -> c_int;
    fn pastix_task_solve(
        pastix_data: *mut PastixData,
        m: Int,
        nrhs: Int,
        b: *mut c_void,
        ldb: Int,
    ) -> c_int;
    fn pastixBlasSetNumThreadsOne() -> c_int;

    fn spmInit(spm: *mut SpmMatrix);
    fn spmAlloc(spm: *mut SpmMatrix);
    fn spmExit(spm: *mut SpmMatrix);
    fn spmUpdateComputedFields(spm: *mut SpmMatrix);

    fn MPI_Initialized(flag: *mut c_int) -> c_int;
    fn MPI_Init_thread(
        argc: *mut c_int,
        argv: *mut *mut *mut c_char,
        required: c_int,
        provided: *mut c_int,
    ) -> c_int;
    fn MPI_Query_thread(provided: *mut c_int) -> c_int;
    /// `MPI_COMM_WORLD` is the address of this global.
    static ompi_mpi_comm_world: PredefinedCommunicator;
}

static PROCESS_SETUP: OnceLock<Result<(), String>> = OnceLock::new();

/// Initializes MPI (as a singleton, without `mpirun`) and pins BLAS to one thread, once per
/// process; later calls return the first call's outcome. Fails if MPI does not start with
/// `MPI_THREAD_MULTIPLE`: PaStiX instances may run on several threads at once (the test
/// binaries do). ccx-rs initializes MPI itself and never finalizes it: PaStiX would otherwise
/// finalize it with its last instance, and MPI cannot be initialized twice in a process.
pub fn start() -> Result<(), String> {
    PROCESS_SETUP.get_or_init(set_up_process).clone()
}

/// `MPI_COMM_WORLD`, after [`start`].
fn world() -> Result<Comm, SolverError> {
    start().map_err(SolverError::Failed)?;
    Ok((&raw const ompi_mpi_comm_world).cast_mut().cast())
}

/// What [`start`] does, run once per process by its `OnceLock`.
fn set_up_process() -> Result<(), String> {
    let mpi = |code: c_int, call: &str| {
        if code == MPI_SUCCESS {
            Ok(())
        } else {
            Err(format!("{call} failed with code {code}"))
        }
    };
    let mut initialized = 0;
    let mut provided = 0;
    // SAFETY: MPI calls with valid out-pointers (MPI_Init_thread accepts null argc and argv),
    // initializing MPI only if nothing has.
    unsafe {
        mpi(MPI_Initialized(&mut initialized), "MPI_Initialized")?;
        if initialized == 0 {
            let code = MPI_Init_thread(
                ptr::null_mut(),
                ptr::null_mut(),
                MPI_THREAD_MULTIPLE,
                &mut provided,
            );
            mpi(code, "MPI_Init_thread")?;
        } else {
            mpi(MPI_Query_thread(&mut provided), "MPI_Query_thread")?;
        }
    }
    if provided < MPI_THREAD_MULTIPLE {
        return Err(format!(
            "MPI provides thread support level {provided}, PaStiX needs \
             MPI_THREAD_MULTIPLE ({MPI_THREAD_MULTIPLE})"
        ));
    }
    // SAFETY: a plain call, after MPI is initialized.
    unsafe { pastixBlasSetNumThreadsOne() };
    Ok(())
}

fn check(code: c_int, step: &str) -> Result<(), SolverError> {
    if code == PASTIX_SUCCESS {
        Ok(())
    } else {
        Err(SolverError::Failed(format!(
            "PaStiX {step} failed with code {code}"
        )))
    }
}

/// A symmetric matrix in spm's format, with spm-allocated arrays.
pub struct Spm(Box<SpmMatrix>);

impl Spm {
    /// The symmetric matrix with one triangle in base-0 compressed columns (`col_ptr`,
    /// `row_idx`, `values`).
    pub fn symmetric_csc(
        col_ptr: &[Int],
        row_idx: &[Int],
        values: &[f64],
    ) -> Result<Self, SolverError> {
        check_csc(col_ptr, row_idx, values)?;
        let too_large = |_| SolverError::Failed("the matrix is too large for spm".into());
        let n = Int::try_from(col_ptr.len() - 1).map_err(too_large)?;
        let nnz = Int::try_from(row_idx.len()).map_err(too_large)?;
        start().map_err(SolverError::Failed)?;
        // SAFETY: an all-zero spmatrix_t (integers and null pointers) is what spmInit expects
        // to overwrite; the arrays spmAlloc returns are checked for null and have the sizes
        // it allocates for a CSC matrix of `n` rows and `nnz` entries with one dof.
        unsafe {
            let mut spm = Box::new(std::mem::zeroed::<SpmMatrix>());
            spmInit(&mut *spm);
            spm.mtxtype = SPM_SYMMETRIC;
            spm.flttype = SPM_DOUBLE;
            spm.fmttype = SPM_CSC;
            spm.baseval = 0;
            spm.n = n;
            spm.nnz = nnz;
            spm.dof = 1;
            spmUpdateComputedFields(&mut *spm);
            spmAlloc(&mut *spm);
            let spm = Self(spm);
            if spm.0.colptr.is_null() || spm.0.rowptr.is_null() || spm.0.values.is_null() {
                return Err(SolverError::Failed(
                    "spm could not allocate the matrix".into(),
                ));
            }
            ptr::copy_nonoverlapping(col_ptr.as_ptr(), spm.0.colptr, col_ptr.len());
            ptr::copy_nonoverlapping(row_idx.as_ptr(), spm.0.rowptr, row_idx.len());
            ptr::copy_nonoverlapping(values.as_ptr(), spm.0.values.cast(), values.len());
            Ok(spm)
        }
    }
}

/// Checks that `col_ptr`, `row_idx` and `values` are base-0 compressed columns of a square
/// matrix: spm and PaStiX index with them unchecked.
fn check_csc(col_ptr: &[Int], row_idx: &[Int], values: &[f64]) -> Result<(), SolverError> {
    let invalid = |what: &str| {
        Err(SolverError::Failed(format!(
            "invalid matrix for spm: {what}"
        )))
    };
    let Some(&last) = col_ptr.last() else {
        return invalid("no column pointers");
    };
    if values.len() != row_idx.len() {
        return invalid("as many values as row indices are needed");
    }
    if col_ptr[0] != 0
        || col_ptr.windows(2).any(|w| w[0] > w[1])
        || usize::try_from(last) != Ok(row_idx.len())
    {
        return invalid("the column pointers must rise from 0 to the number of entries");
    }
    let n = col_ptr.len() - 1;
    if row_idx
        .iter()
        .any(|&row| usize::try_from(row).map_or(true, |row| row >= n))
    {
        return invalid("a row index is out of range");
    }
    Ok(())
}

/// Checks that `permutation` and `inverse` are permutations of `0..n` and inverse to each
/// other: PaStiX indexes with them unchecked.
fn check_permutation(permutation: &[Int], inverse: &[Int], n: Int) -> Result<(), SolverError> {
    let lengths_match =
        usize::try_from(n).is_ok_and(|n| permutation.len() == n && inverse.len() == n);
    let inverse_to_each_other = permutation.iter().enumerate().all(|(old, &new)| {
        usize::try_from(new)
            .ok()
            .and_then(|new| inverse.get(new))
            .is_some_and(|&back| usize::try_from(back) == Ok(old))
    });
    if lengths_match && inverse_to_each_other {
        Ok(())
    } else {
        Err(SolverError::Failed(format!(
            "the elimination order is not a permutation of the matrix's {n} unknowns with its \
             inverse"
        )))
    }
}

impl Drop for Spm {
    fn drop(&mut self) {
        // SAFETY: the matrix was set up by spmInit/spmAlloc and is freed once.
        unsafe { spmExit(&mut *self.0) }
    }
}

/// One PaStiX instance (`pastix_data_t`) with the matrix it solves and its parameter arrays,
/// all of which PaStiX keeps pointers to: the ordering stores the matrix in the instance
/// (`pastix_data->csc`) and the solve reads it. Dropping the instance finalizes PaStiX before
/// its fields are freed.
pub struct Instance {
    data: *mut PastixData,
    spm: Spm,
    iparm: Box<[Int; IPARM_SIZE]>,
    _dparm: Box<[f64; DPARM_SIZE]>,
}

impl Instance {
    /// An LLᵀ instance for `spm` on `threads` threads with the static scheduler, printing
    /// nothing.
    pub fn new(spm: Spm, threads: usize) -> Result<Self, SolverError> {
        // No thread is bound to a core (macOS cannot bind threads).
        let unbound: Vec<c_int> = vec![-1; threads];
        let threads = Int::try_from(threads)
            .map_err(|_| SolverError::Failed(format!("{threads} threads is too many")))?;
        let comm = world()?;
        let (mut iparm, mut dparm) = parameters(threads);
        let mut data = ptr::null_mut();
        // SAFETY: the parameter arrays have PaStiX's sizes and live in boxes that move into
        // the instance, which finalizes PaStiX before they are freed; `unbound` has an entry
        // per thread and is only read during the call.
        unsafe {
            pastixInitWithAffinity(
                &mut data,
                comm,
                iparm.as_mut_ptr(),
                dparm.as_mut_ptr(),
                unbound.as_ptr(),
            )
        };
        if data.is_null() {
            return Err(SolverError::Failed("PaStiX could not start".into()));
        }
        Ok(Self {
            data,
            spm,
            iparm,
            _dparm: dparm,
        })
    }

    /// Orders the matrix with the elimination order `permutation` (`permutation[old] = new`)
    /// and its inverse, then runs the symbolic factorization and mapping.
    pub fn analyze_with_order(
        &mut self,
        permutation: &[Int],
        inverse: &[Int],
    ) -> Result<(), SolverError> {
        check_permutation(permutation, inverse, self.spm.0.n)?;
        self.iparm[IPARM_ORDERING] = PASTIX_ORDER_PERSONAL;
        let mut order = Order {
            baseval: 0,
            vertnbr: self.spm.0.n,
            cblknbr: 0,
            permtab: permutation.as_ptr().cast_mut(),
            peritab: inverse.as_ptr().cast_mut(),
            rangtab: ptr::null_mut(),
            treetab: ptr::null_mut(),
            selevtx: ptr::null_mut(),
            sndenbr: 0,
            sndetab: ptr::null_mut(),
            peritab_exp: ptr::null_mut(),
        };
        // SAFETY: with a personal ordering of base 0, PaStiX only copies `permtab` and
        // `peritab` (n entries each) out of `order`.
        let code = unsafe { pastix_subtask_order(self.data, &*self.spm.0, &mut order) };
        check(code, "ordering")?;
        self.symbolic_factorization()
    }

    /// Orders the matrix with PaStiX's own Scotch ordering, then runs the symbolic
    /// factorization and mapping.
    pub fn analyze_with_scotch(&mut self) -> Result<(), SolverError> {
        self.iparm[IPARM_ORDERING] = PASTIX_ORDER_SCOTCH;
        // SAFETY: an initialized instance and spm; with no order passed back (null), PaStiX
        // keeps the ordering it computes in the instance.
        let code = unsafe { pastix_subtask_order(self.data, &*self.spm.0, ptr::null_mut()) };
        check(code, "ordering")?;
        self.symbolic_factorization()
    }

    /// Symbolic factorization, reordering and mapping, after the ordering.
    fn symbolic_factorization(&mut self) -> Result<(), SolverError> {
        // SAFETY: an initialized instance that has been ordered.
        unsafe {
            check(pastix_subtask_symbfact(self.data), "symbolic factorization")?;
            check(pastix_subtask_reordering(self.data), "reordering")?;
            check(pastix_subtask_blend(self.data), "mapping")
        }
    }

    /// Stored entries of L, the diagonal included: PaStiX counts the strictly lower part.
    pub fn factor_values(&self, size: usize) -> Result<usize, SolverError> {
        usize::try_from(self.iparm[IPARM_NNZEROS])
            .map(|strictly_lower| strictly_lower + size)
            .map_err(|_| SolverError::Failed("PaStiX's nnz(L) overflowed".into()))
    }

    /// Pivots the last factorization replaced because they were below the pivot threshold.
    pub fn static_pivots(&self) -> Int {
        self.iparm[IPARM_STATIC_PIVOTING]
    }

    /// Numerical factorization of the analyzed matrix.
    pub fn factorize(&mut self) -> Result<(), SolverError> {
        // SAFETY: the instance's own matrix; PaStiX fails with an error code if the instance
        // has not been analyzed.
        let code = unsafe { pastix_task_numfact(self.data, &mut *self.spm.0) };
        check(code, "factorization")
    }

    /// Solves in place with the factorization; `x` has an entry per unknown.
    pub fn solve(&mut self, x: &mut [f64]) -> Result<(), SolverError> {
        let n = self.spm.0.n;
        if usize::try_from(n) != Ok(x.len()) {
            return Err(SolverError::Failed(format!(
                "a right-hand side of {} entries for {n} unknowns",
                x.len()
            )));
        }
        // SAFETY: an instance of order `n` and a right-hand side of `n` entries; PaStiX fails
        // with an error code if the instance has not been factorized.
        let code = unsafe { pastix_task_solve(self.data, n, 1, x.as_mut_ptr().cast(), n) };
        check(code, "solve")
    }
}

impl Drop for Instance {
    fn drop(&mut self) {
        // SAFETY: the instance was started by pastixInit and is finalized once.
        unsafe { pastixFinalize(&mut self.data) }
    }
}

/// PaStiX's parameters for an LLᵀ on `threads` threads with the static scheduler.
fn parameters(threads: Int) -> (Box<[Int; IPARM_SIZE]>, Box<[f64; DPARM_SIZE]>) {
    let mut iparm = Box::new([0; IPARM_SIZE]);
    let mut dparm = Box::new([0.0; DPARM_SIZE]);
    // SAFETY: arrays of the sizes PaStiX fills.
    unsafe { pastixInitParam(iparm.as_mut_ptr(), dparm.as_mut_ptr()) };
    iparm[IPARM_VERBOSE] = PASTIX_VERBOSE_NOT;
    iparm[IPARM_FACTORIZATION] = PASTIX_FACT_LLT;
    iparm[IPARM_SCHEDULER] = PASTIX_SCHED_STATIC;
    iparm[IPARM_THREAD_NBR] = threads;
    // A negative value is an absolute pivot threshold (a positive one would be relative to
    // the matrix's Frobenius norm): a pivot with |a| below it is replaced and counted.
    dparm[DPARM_EPSILON_MAGN_CTRL] = -PIVOT_TOLERANCE;
    (iparm, dparm)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn accepts_compressed_columns_and_rejects_broken_ones() {
        assert!(check_csc(&[0, 1, 3], &[0, 0, 1], &[1.0, 2.0, 3.0]).is_ok());
        assert!(check_csc(&[0], &[], &[]).is_ok());
        assert!(check_csc(&[], &[], &[]).is_err());
        assert!(check_csc(&[0, 1, 3], &[0, 0, 1], &[1.0, 2.0]).is_err());
        assert!(check_csc(&[0, 2, 1], &[0, 0], &[1.0, 2.0]).is_err());
        assert!(check_csc(&[0, 1, 2], &[0, 1, 1], &[1.0, 2.0, 3.0]).is_err());
        assert!(check_csc(&[0, 1, 2], &[0, 2], &[1.0, 2.0]).is_err());
        assert!(check_csc(&[0, 1, 2], &[0, -1], &[1.0, 2.0]).is_err());
    }

    #[test]
    fn accepts_only_a_permutation_with_its_inverse() {
        assert!(check_permutation(&[2, 0, 1], &[1, 2, 0], 3).is_ok());
        assert!(check_permutation(&[2, 0, 1], &[1, 2, 0], 4).is_err());
        assert!(check_permutation(&[2, 0, 1], &[1, 2], 3).is_err());
        assert!(check_permutation(&[0, 0, 1], &[0, 2, 1], 3).is_err());
        assert!(check_permutation(&[3, 0, 1], &[1, 2, 0], 3).is_err());
        assert!(check_permutation(&[-1, 0, 1], &[1, 2, 0], 3).is_err());
    }
}
