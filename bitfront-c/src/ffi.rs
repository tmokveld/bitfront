//! Memory rules shared by all entry points. No caller pointer becomes a Rust
//! reference until its shape has been checked. Only the caller can guarantee
//! actual allocation extent, provenance, initialization and aliasing.

use crate::{Error, OK, Result, Status};
use std::mem::MaybeUninit;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::{ptr, slice};

pub(crate) fn guard(run: impl FnOnce() -> Result<()>) -> Status {
    match catch_unwind(AssertUnwindSafe(run)) {
        Ok(Ok(())) => OK,
        Ok(Err(error)) => error as Status,
        Err(payload) => {
            // A custom panic payload can itself panic in Drop. Release ordinary
            // secondary messages too, but never run a second unknown destructor.
            if let Err(secondary) = catch_unwind(AssertUnwindSafe(|| drop(payload)))
                && !secondary.is::<&'static str>()
                && !secondary.is::<String>()
            {
                std::mem::forget(secondary);
            }
            Error::Panic as Status
        }
    }
}

fn check<T>(p: *const T, len: usize) -> Result<()> {
    if len > isize::MAX as usize / size_of::<T>()
        || p.addr().checked_add(len * size_of::<T>()).is_none()
    {
        return Err(Error::Overflow);
    }
    if p.is_null() || !p.is_aligned() {
        return Err(Error::Argument);
    }
    Ok(())
}

// SAFETY contract for all helpers below: non-null, well-shaped pointers must
// satisfy the header's storage and lifetime requirements for the whole call.
// In particular 'a never outlives the calling foreign frame.
pub(crate) unsafe fn borrow<'a, T>(p: *const T) -> Result<&'a T> {
    check(p, 1)?;
    // SAFETY: checked shape, caller provides a live immutable object.
    Ok(unsafe { &*p })
}

// Mutable handles require exclusive access for the whole call.
pub(crate) unsafe fn exclusive<'a, T>(p: *mut T) -> Result<&'a mut T> {
    check(p, 1)?;
    // SAFETY: checked shape, caller supplies one live, exclusively held object.
    Ok(unsafe { &mut *p })
}

pub(crate) unsafe fn array<'a, T>(p: *const T, len: usize) -> Result<&'a [T]> {
    if len == 0 {
        return Ok(&[]);
    }
    check(p, len)?;
    // SAFETY: checked shape, caller provides a single initialized allocation.
    Ok(unsafe { slice::from_raw_parts(p, len) })
}

#[repr(C)]
#[derive(Clone, Copy)]
pub(crate) struct Bytes {
    pub data: *const u8,
    pub len: usize,
}

impl Bytes {
    pub(crate) unsafe fn view<'a>(self) -> Result<&'a [u8]> {
        // SAFETY: byte storage is borrowed for this call only.
        unsafe { array(self.data, self.len) }
    }
}

pub(crate) unsafe fn views<'a>(p: *const Bytes, count: usize) -> Result<Vec<&'a [u8]>> {
    // SAFETY: the descriptor array and its byte buffers live through the call.
    let records = unsafe { array(p, count)? };
    let mut views = Vec::new();
    views
        .try_reserve_exact(count)
        .map_err(|_| Error::Overflow)?;
    for record in records {
        // SAFETY: each nested buffer is checked separately before use.
        views.push(unsafe { record.view()? });
    }
    Ok(views)
}

// T is always a frozen repr(C) v1 prefix starting with a uint32_t size.
// A future version must check each extension separately, not enlarge T here.
pub(crate) unsafe fn options<T: Copy + Default>(p: *const T) -> Result<T> {
    if p.is_null() {
        return Ok(T::default());
    }
    check(p, 1)?;
    // SAFETY: the prefix is aligned and cannot wrap. Until the caller's size
    // is known, only the initialized leading size word may be read.
    let size = unsafe { p.cast::<u32>().read() } as usize;
    if size < size_of::<T>() {
        return Err(Error::Options);
    }
    // SAFETY: size covers the initialized v1 prefix. Never read a future tail.
    Ok(unsafe { p.read() })
}

pub(crate) unsafe fn initialize<T: Default>(p: *mut T, size: usize) -> Status {
    guard(|| {
        check(p.cast::<u8>(), size)?;
        if size < size_of::<T>() {
            return Err(Error::Options);
        }
        check(p, 1)?;
        // SAFETY: writes only this version's prefix, without reading storage.
        unsafe { p.write(T::default()) };
        Ok(())
    })
}

pub(crate) unsafe fn output<T>(p: *mut T, run: impl FnOnce() -> Result<T>) -> Status {
    guard(|| {
        check(p, 1)?;
        let value = run()?;
        // SAFETY: output is aligned, exclusive and may be uninitialized.
        unsafe { p.write(value) };
        Ok(())
    })
}

pub(crate) unsafe fn outputs<'a, T>(p: *mut T, count: usize) -> Result<&'a mut [MaybeUninit<T>]> {
    if count == 0 {
        return Ok(&mut []);
    }
    check(p, count)?;
    // SAFETY: only form references to MaybeUninit in caller output storage.
    Ok(unsafe { slice::from_raw_parts_mut(p.cast(), count) })
}

pub(crate) unsafe fn handle<T>(p: *mut *mut T, run: impl FnOnce() -> Result<T>) -> Status {
    guard(|| {
        check(p, 1)?;
        // SAFETY: the caller supplies a fresh, exclusive output slot.
        unsafe { p.write(ptr::null_mut()) };
        let owned = Box::new(run()?);
        // SAFETY: transfer ownership only after every fallible operation.
        unsafe { p.write(Box::into_raw(owned)) };
        Ok(())
    })
}

pub(crate) unsafe fn release<T>(p: *mut T) {
    if !p.is_null() {
        guard(|| {
            check(p, 1)?;
            // SAFETY: caller returns this library's Box once, after last use.
            drop(unsafe { Box::from_raw(p) });
            Ok(())
        });
    }
}
