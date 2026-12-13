//! numerical kernels shared by the standalone runner and browser workers
//! only buffers owned by this module may cross the ABI

use std::cell::RefCell;

pub mod aperture;
pub mod confined;
pub mod diagnostics;
pub mod fields;
pub mod initial;
pub mod many;
pub mod methods;
pub mod periodic;
pub mod simulation;

thread_local! {
    static BUFFERS: RefCell<Vec<Box<[f64]>>> = const { RefCell::new(Vec::new()) };
}

#[no_mangle]
pub extern "C" fn alloc(count: usize) -> *mut f64 {
    if count == 0 || count > 6 * 128usize.pow(3) {
        return std::ptr::null_mut();
    }
    BUFFERS.with_borrow_mut(|buffers| {
        let mut buffer = vec![0.0; count].into_boxed_slice();
        let ptr = buffer.as_mut_ptr();
        buffers.push(buffer);
        ptr
    })
}

pub fn with_buffer(ptr: *mut f64, count: usize, f: impl FnOnce(&mut [f64]) -> i32) -> i32 {
    BUFFERS.with_borrow_mut(|buffers| {
        match buffers
            .iter_mut()
            .find(|a| std::ptr::eq(a.as_ptr(), ptr) && a.len() == count)
        {
            Some(buf) => f(buf),
            None => -1,
        }
    })
}

#[no_mangle]
pub extern "C" fn release(ptr: *mut f64, count: usize) {
    BUFFERS.with_borrow_mut(|buffers| {
        buffers.retain(|a| !std::ptr::eq(a.as_ptr(), ptr) || a.len() != count);
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_unknown_and_stale_buffer_handles() {
        assert!(alloc(0).is_null());
        assert!(alloc(usize::MAX).is_null());
        let handle = alloc(20);
        assert_eq!(with_buffer(handle, 19, |_| 0), -1);
        release(handle, 19);
        assert_eq!(
            with_buffer(handle, 20, |a| {
                a[19] = 3.0;
                0
            }),
            0
        );
        assert_eq!(with_buffer(handle, 20, |a| a[19] as i32), 3);
        release(handle, 20);
        assert_eq!(with_buffer(handle, 20, |_| 0), -1);
    }
}
