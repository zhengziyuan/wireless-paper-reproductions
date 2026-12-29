"""Windows Job accounting and read leases for a bounded numerical worker.

A Job owns the complete new process tree. File leases deny replacement of
retained inputs. Reacquire and check them after every supervisor restart.
"""
import ctypes
from ctypes import wintypes
import hashlib
import msvcrt
import os
from pathlib import Path
import stat

GENERIC_READ = 0x80000000
FILE_SHARE_READ = 1
OPEN_EXISTING = 3
FILE_FLAG_OPEN_REPARSE_POINT = 0x00200000
FILE_FLAG_BACKUP_SEMANTICS = 0x02000000
FILE_ATTRIBUTE_REPARSE_POINT = 0x400
INVALID_HANDLE_VALUE = ctypes.c_void_p(-1).value


class HeldFiles:
    def __init__(self, root):
        root=Path(root)
        if not root.is_absolute() or root.resolve(strict=True)!=root.absolute() or not root.is_dir():
            raise ValueError('existing nonredirected absolute root required')
        self.root=root.absolute();self.files={};self.closed=False
        self.api=ctypes.WinDLL('kernel32',use_last_error=True)
        self.api.CreateFileW.argtypes=[wintypes.LPCWSTR,wintypes.DWORD,wintypes.DWORD,ctypes.c_void_p,
                                      wintypes.DWORD,wintypes.DWORD,wintypes.HANDLE]
        self.api.CreateFileW.restype=wintypes.HANDLE
        self.api.GetFinalPathNameByHandleW.argtypes=[wintypes.HANDLE,wintypes.LPWSTR,wintypes.DWORD,wintypes.DWORD]
        self.api.GetFinalPathNameByHandleW.restype=wintypes.DWORD
        self.api.CloseHandle.argtypes=[wintypes.HANDLE];self.api.CloseHandle.restype=wintypes.BOOL

    def hold_and_read(self, path, limit=4*1024*1024):
        if self.closed:raise RuntimeError('closed session cannot be resumed')
        path=Path(path)
        if not path.is_absolute() or self.root not in path.absolute().parents:
            raise ValueError('path outside held root')
        if path in self.files:raise ValueError('file already held')
        if type(limit) is not int or not 0<limit<=8*1024*1024:raise ValueError('invalid read cap')
        st=os.lstat(path)
        if stat.S_ISLNK(st.st_mode) or getattr(st,'st_file_attributes',0)&FILE_ATTRIBUTE_REPARSE_POINT or not stat.S_ISREG(st.st_mode):
            raise ValueError('regular non-reparse file required')
        handle=self.api.CreateFileW(str(path),GENERIC_READ,FILE_SHARE_READ,None,OPEN_EXISTING,FILE_FLAG_OPEN_REPARSE_POINT,None)
        if not handle or handle==INVALID_HANDLE_VALUE:raise ctypes.WinError(ctypes.get_last_error())
        fd=None
        try:
            buffer=ctypes.create_unicode_buffer(32768)
            size=self.api.GetFinalPathNameByHandleW(handle,buffer,len(buffer),0)
            if not size or size>=len(buffer):raise ctypes.WinError(ctypes.get_last_error())
            final=buffer.value
            if final.startswith('\\\\?\\'):final=final[4:]
            if os.path.normcase(os.path.normpath(final))!=os.path.normcase(os.path.normpath(str(path))):
                raise ValueError('opened handle resolves to a different path')
            fd=msvcrt.open_osfhandle(int(handle),os.O_RDONLY|os.O_BINARY)
            handle=None
            info=os.fstat(fd)
            if not stat.S_ISREG(info.st_mode) or info.st_size>limit:raise ValueError('file exceeds bound')
            parts=[];remaining=info.st_size
            while remaining:
                chunk=os.read(fd,min(65536,remaining))
                if not chunk:raise OSError('short read')
                parts.append(chunk);remaining-=len(chunk)
            if os.read(fd,1):raise OSError('file grew during read')
            data=b''.join(parts)
            self.files[path]=(fd,hashlib.sha256(data).hexdigest(),(info.st_dev,info.st_ino,info.st_size))
            fd=None
            return data
        finally:
            if fd is not None:os.close(fd)
            if handle:self.api.CloseHandle(handle)

    def assert_open(self):
        if self.closed:raise RuntimeError('closed session cannot authorize continuation')
        for path,(fd,_,identity) in self.files.items():
            info=os.fstat(fd)
            if (info.st_dev,info.st_ino,info.st_size)!=identity:
                raise RuntimeError('held file descriptor identity changed')
            handle=msvcrt.get_osfhandle(fd);buffer=ctypes.create_unicode_buffer(32768)
            size=self.api.GetFinalPathNameByHandleW(handle,buffer,len(buffer),0)
            if not size or size>=len(buffer):raise ctypes.WinError(ctypes.get_last_error())
            final=buffer.value
            if final.startswith('\\\\?\\'):final=final[4:]
            if os.path.normcase(os.path.normpath(final))!=os.path.normcase(os.path.normpath(str(path))):
                raise RuntimeError('held file final path changed')
        return True

    def close(self):
        if not self.closed:
            for fd,_,_ in self.files.values():os.close(fd)
            self.closed=True

    def __enter__(self):return self
    def __exit__(self,*_):self.close()


class HeldDirectory:
    """Hold a directory against rename/delete while allowing child creation."""
    def __init__(self,root,directory):
        root=Path(root);directory=Path(directory)
        if (not root.is_absolute() or not directory.is_absolute() or root.resolve(strict=True)!=root.absolute() or
                directory.resolve(strict=True)!=directory.absolute() or root not in directory.parents):
            raise ValueError('nonredirected directory below root required')
        st=os.lstat(directory)
        if stat.S_ISLNK(st.st_mode) or getattr(st,'st_file_attributes',0)&FILE_ATTRIBUTE_REPARSE_POINT or not stat.S_ISDIR(st.st_mode):
            raise ValueError('regular directory required')
        api=ctypes.WinDLL('kernel32',use_last_error=True)
        api.CreateFileW.argtypes=[wintypes.LPCWSTR,wintypes.DWORD,wintypes.DWORD,ctypes.c_void_p,
                                 wintypes.DWORD,wintypes.DWORD,wintypes.HANDLE]
        api.CreateFileW.restype=wintypes.HANDLE
        api.GetFinalPathNameByHandleW.argtypes=[wintypes.HANDLE,wintypes.LPWSTR,wintypes.DWORD,wintypes.DWORD]
        api.GetFinalPathNameByHandleW.restype=wintypes.DWORD
        api.CloseHandle.argtypes=[wintypes.HANDLE];api.CloseHandle.restype=wintypes.BOOL
        handle=api.CreateFileW(str(directory),GENERIC_READ,FILE_SHARE_READ|2,None,OPEN_EXISTING,
                               FILE_FLAG_BACKUP_SEMANTICS|FILE_FLAG_OPEN_REPARSE_POINT,None)
        if not handle or handle==INVALID_HANDLE_VALUE:raise ctypes.WinError(ctypes.get_last_error())
        self.api=api;self.handle=handle;self.path=directory.absolute();self.closed=False
        try:self.assert_open()
        except BaseException:self.close();raise

    def assert_open(self):
        if self.closed:raise RuntimeError('closed directory handle is not authority')
        buffer=ctypes.create_unicode_buffer(32768)
        size=self.api.GetFinalPathNameByHandleW(self.handle,buffer,len(buffer),0)
        if not size or size>=len(buffer):raise ctypes.WinError(ctypes.get_last_error())
        final=buffer.value
        if final.startswith('\\\\?\\'):final=final[4:]
        if os.path.normcase(os.path.normpath(final))!=os.path.normcase(os.path.normpath(str(self.path))):
            raise ValueError('held directory identity changed')
        return True

    def close(self):
        if not self.closed:
            if not self.api.CloseHandle(self.handle):raise ctypes.WinError(ctypes.get_last_error())
            self.closed=True


class _IO_COUNTERS(ctypes.Structure):
    _fields_ = [(name, ctypes.c_uint64) for name in (
        'ReadOperationCount', 'WriteOperationCount', 'OtherOperationCount',
        'ReadTransferCount', 'WriteTransferCount', 'OtherTransferCount')]


class _BASIC_LIMITS(ctypes.Structure):
    _fields_ = [('PerProcessUserTimeLimit', ctypes.c_int64),
                ('PerJobUserTimeLimit', ctypes.c_int64),
                ('LimitFlags', wintypes.DWORD),
                ('MinimumWorkingSetSize', ctypes.c_size_t),
                ('MaximumWorkingSetSize', ctypes.c_size_t),
                ('ActiveProcessLimit', wintypes.DWORD),
                ('Affinity', ctypes.c_size_t),
                ('PriorityClass', wintypes.DWORD),
                ('SchedulingClass', wintypes.DWORD)]


class _EXTENDED_LIMITS(ctypes.Structure):
    _fields_ = [('BasicLimitInformation', _BASIC_LIMITS),
                ('IoInfo', _IO_COUNTERS),
                ('ProcessMemoryLimit', ctypes.c_size_t),
                ('JobMemoryLimit', ctypes.c_size_t),
                ('PeakProcessMemoryUsed', ctypes.c_size_t),
                ('PeakJobMemoryUsed', ctypes.c_size_t)]


class WindowsKillOnCloseJob:
    """One held Job handle: loss of the guard requests child termination."""
    def __init__(self):
        if os.name != 'nt':
            raise OSError('Windows required')
        self.api = ctypes.WinDLL('kernel32', use_last_error=True)
        self.api.CreateJobObjectW.argtypes = [ctypes.c_void_p, wintypes.LPCWSTR]
        self.api.CreateJobObjectW.restype = wintypes.HANDLE
        self.api.SetInformationJobObject.argtypes = [wintypes.HANDLE, ctypes.c_int,
                                                     ctypes.c_void_p, wintypes.DWORD]
        self.api.SetInformationJobObject.restype = wintypes.BOOL
        self.api.AssignProcessToJobObject.argtypes = [wintypes.HANDLE, wintypes.HANDLE]
        self.api.AssignProcessToJobObject.restype = wintypes.BOOL
        self.api.CloseHandle.argtypes = [wintypes.HANDLE]
        self.api.CloseHandle.restype = wintypes.BOOL
        self.handle = self.api.CreateJobObjectW(None, None)
        if not self.handle:
            raise ctypes.WinError(ctypes.get_last_error())
        limits = _EXTENDED_LIMITS()
        limits.BasicLimitInformation.LimitFlags = 0x2000  # KILL_ON_JOB_CLOSE
        if not self.api.SetInformationJobObject(self.handle, 9, ctypes.byref(limits), ctypes.sizeof(limits)):
            error = ctypes.WinError(ctypes.get_last_error())
            self.close()
            raise error

    def assign(self, proc):
        if not self.api.AssignProcessToJobObject(self.handle, wintypes.HANDLE(int(proc._handle))):
            raise ctypes.WinError(ctypes.get_last_error())

    def close(self):
        if self.handle:
            if not self.api.CloseHandle(self.handle):
                raise ctypes.WinError(ctypes.get_last_error())
            self.handle = None


class _BASIC_ACCOUNTING(ctypes.Structure):
    _fields_ = [('TotalUserTime', ctypes.c_int64), ('TotalKernelTime', ctypes.c_int64),
                ('ThisPeriodTotalUserTime', ctypes.c_int64),
                ('ThisPeriodTotalKernelTime', ctypes.c_int64),
                ('TotalPageFaultCount', wintypes.DWORD), ('TotalProcesses', wintypes.DWORD),
                ('ActiveProcesses', wintypes.DWORD), ('TotalTerminatedProcesses', wintypes.DWORD)]


class _ACCOUNTING_AND_IO(ctypes.Structure):
    _fields_ = [('BasicInfo', _BASIC_ACCOUNTING), ('IoInfo', _IO_COUNTERS)]


def _query_job(job):
    api = job.api
    api.QueryInformationJobObject.argtypes = [wintypes.HANDLE, ctypes.c_int,
                                              ctypes.c_void_p, wintypes.DWORD,
                                              ctypes.POINTER(wintypes.DWORD)]
    api.QueryInformationJobObject.restype = wintypes.BOOL
    report = _ACCOUNTING_AND_IO()
    if not api.QueryInformationJobObject(job.handle, 8, ctypes.byref(report),
                                         ctypes.sizeof(report), None):
        raise ctypes.WinError(ctypes.get_last_error())
    return {'active_processes': int(report.BasicInfo.ActiveProcesses),
            'write_transfer_bytes': int(report.IoInfo.WriteTransferCount)}


def _terminate_job(job):
    job.api.TerminateJobObject.argtypes = [wintypes.HANDLE, wintypes.UINT]
    job.api.TerminateJobObject.restype = wintypes.BOOL
    if not job.api.TerminateJobObject(job.handle, 1):
        raise ctypes.WinError(ctypes.get_last_error())


def _creation_filetime(process):
    kernel = ctypes.WinDLL('kernel32', use_last_error=True)
    kernel.GetProcessTimes.argtypes = [wintypes.HANDLE] + [ctypes.POINTER(wintypes.FILETIME)] * 4
    kernel.GetProcessTimes.restype = wintypes.BOOL
    created, exited, kernel_time, user_time = (wintypes.FILETIME() for _ in range(4))
    if not kernel.GetProcessTimes(wintypes.HANDLE(int(process._handle)), ctypes.byref(created),
                                  ctypes.byref(exited), ctypes.byref(kernel_time), ctypes.byref(user_time)):
        raise ctypes.WinError(ctypes.get_last_error())
    return (int(created.dwHighDateTime) << 32) | int(created.dwLowDateTime)


def _in_job(process, job):
    kernel=ctypes.WinDLL('kernel32',use_last_error=True)
    kernel.IsProcessInJob.argtypes=[wintypes.HANDLE,wintypes.HANDLE,ctypes.POINTER(wintypes.BOOL)]
    kernel.IsProcessInJob.restype=wintypes.BOOL
    answer=wintypes.BOOL()
    if not kernel.IsProcessInJob(wintypes.HANDLE(int(process._handle)),job.handle,ctypes.byref(answer)):
        raise ctypes.WinError(ctypes.get_last_error())
    return bool(answer.value)


def _running_bound(process,job,pid,creation):
    if process.pid!=pid or process.poll() is not None or _creation_filetime(process)!=creation or not _in_job(process,job):
        raise ValueError('writer process identity or Job membership differs')
