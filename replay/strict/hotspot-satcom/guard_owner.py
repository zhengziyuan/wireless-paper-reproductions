"""Optional guard-to-worker identity handshake; no environment or stdout secrets."""
import ctypes
import json
import os
import re
import sys
from pathlib import Path


def creation_filetime():
    """Creation FILETIME for this Windows process, from its live kernel handle."""
    from ctypes import wintypes
    class FILETIME(ctypes.Structure):
        _fields_=[('low',wintypes.DWORD),('high',wintypes.DWORD)]
    k=ctypes.WinDLL('kernel32',use_last_error=True)
    k.GetCurrentProcess.restype=wintypes.HANDLE
    k.GetProcessTimes.argtypes=[wintypes.HANDLE]+[ctypes.POINTER(FILETIME)]*4
    k.GetProcessTimes.restype=wintypes.BOOL
    created,exited,kernel,user=FILETIME(),FILETIME(),FILETIME(),FILETIME()
    if not k.GetProcessTimes(k.GetCurrentProcess(),ctypes.byref(created),ctypes.byref(exited),ctypes.byref(kernel),ctypes.byref(user)):
        raise ctypes.WinError(ctypes.get_last_error())
    return (created.high<<32)|created.low


def required_owner(output,checkpoint_root):
    module=sys.modules.get('_case13_guard_owner')
    owner=getattr(module,'owner',None)
    keys={'schema','pid','creation_filetime','token','output','checkpoint_root','contract_sha256'}
    if not isinstance(owner,dict) or set(owner)!=keys:raise ValueError('guard owner packet is absent or malformed')
    if owner['schema']!='case13-guard-owner-v1' or type(owner['pid']) is not int or owner['pid']!=os.getpid():
        raise ValueError('guard owner PID mismatch')
    if type(owner['creation_filetime']) is not int or owner['creation_filetime']!=creation_filetime():
        raise ValueError('guard owner creation FILETIME mismatch')
    if not isinstance(owner['token'],str) or not re.fullmatch(r'[0-9a-f]{64}',owner['token']):
        raise ValueError('guard owner token invalid')
    if not isinstance(owner['contract_sha256'],str) or not re.fullmatch(r'[0-9a-f]{64}',owner['contract_sha256']):
        raise ValueError('guard owner contract invalid')
    for key,expected in (('output',output),('checkpoint_root',checkpoint_root)):
        actual=owner[key]
        if not isinstance(actual,str) or not Path(actual).is_absolute() or Path(actual).resolve()!=Path(expected).resolve():
            raise ValueError('guard owner path mismatch: '+key)
    return dict(owner)


def owned_lock_text(owner,scheme,start_id):
    if not isinstance(owner,dict):raise ValueError('guard owner missing')
    return json.dumps({'schema':'case13-writer-lock-v1','owner':owner,'scheme':scheme,'start_id':start_id},
                      sort_keys=True,separators=(',',':'))+'\n'


def await_authorization(owner,scheme,start_id,lock_path,context_sha256):
    """Block until the live guard explicitly authorizes this particular writer."""
    if getattr(sys.modules.get('_case13_guard_owner'), 'notify', False):
        message = {'event':'case13-writer-request-v1', 'scheme':scheme, 'start_id':start_id,
                   'lock_path':str(lock_path), 'checkpoint_context_sha256':context_sha256}
        sys.stdout.buffer.write(json.dumps(message,allow_nan=False).encode('ascii')+b'\n')
        sys.stdout.buffer.flush()
    raw=sys.stdin.buffer.readline(8193)
    if not raw or len(raw)>8192 or not raw.endswith(b'\n'):
        raise ValueError('guard lock authorization missing or oversized')
    try:packet=json.loads(raw)
    except (UnicodeDecodeError,ValueError) as error:raise ValueError('invalid guard lock authorization') from error
    keys={'schema','token','scheme','start_id','lock_path','checkpoint_context_sha256'}
    if not isinstance(packet,dict) or set(packet)!=keys:raise ValueError('malformed guard lock authorization')
    if (packet['schema']!='case13-lock-authorized-v1' or packet['token']!=owner['token'] or
        packet['scheme']!=scheme or type(packet['start_id']) is not int or packet['start_id']!=start_id or
        packet['checkpoint_context_sha256']!=context_sha256):
        raise ValueError('guard lock authorization mismatch')
    actual=packet['lock_path']
    if not isinstance(actual,str) or not Path(actual).is_absolute() or Path(actual).resolve()!=Path(lock_path).resolve():
        raise ValueError('guard lock authorization path mismatch')
