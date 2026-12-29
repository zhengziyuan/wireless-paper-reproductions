"""Supervise exactly one new Windows Job, with a finite control channel.

The child waits for its complete owner packet. No suspended or detached PID
can be attached to this supervisor. Space and write checks are observations
with a polling delay, not a file system quota.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import queue
import secrets
import shutil
import subprocess
import threading
import time

from case13_windows import (WindowsKillOnCloseJob, _query_job, _terminate_job,
                            _creation_filetime, _running_bound, HeldDirectory)
from guard_owner import creation_filetime

MiB = 1 << 20
GiB = 1 << 30
EARLY_FREE = 101*GiB
WRITE_STOP = 24*MiB
WALL = 600
POLL = 0.5
LINE_LIMIT = 32768


def utc():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def encode(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False).encode('ascii')


def sha(b):
    return hashlib.sha256(b).hexdigest()


def strict_json(b):
    def flat(pairs):
        x = dict(pairs)
        if len(x) != len(pairs):
            raise ValueError('duplicate field')
        return x

    def bad(v):
        raise ValueError('nonfinite JSON constant '+v)
    return json.loads(b, object_pairs_hook=flat, parse_constant=bad)


def emit(path, data, limit=256*1024):
    wire = encode(data) + b'\n'
    if len(wire) > limit:
        raise ValueError('oversized supervisory record')
    with path.open('xb') as f:
        if f.write(wire) != len(wire):
            raise IOError('short guard write')
        f.flush()
        os.fsync(f.fileno())
    return sha(wire)


def local(path, base, *, already=False):
    path, base = Path(path), Path(base)
    if (not base.is_absolute() or '..' in base.parts or base.resolve(strict=True) != base
            or not path.is_absolute() or '..' in path.parts or base not in path.parents
            or path.resolve(strict=already) != path):
        raise ValueError('outside or redirected path')
    for item in (path, *path.parents):
        if item.is_symlink() or item.is_junction():
            raise ValueError('redirected path')
        if item == base:
            break
    return path


class Slot:
    """Leave the slot in place on any unresolved process or write error."""
    def __init__(self, home, run, task):
        self.home = Path(home)
        self.run = local(run, home, already=True)
        self.path = self.home/'wireless-reproduction-active.lock'
        self.info = dict(schema='single-writer-v1', task=task, run=str(run),
                         pid=os.getpid(), creation=creation_filetime(), created=utc())
        self.closed = False
        self.lease = HeldDirectory(home, self.run)
        try:
            self.digest = emit(self.path, self.info)
        except BaseException:
            self.lease.close()
            raise

    def check(self):
        self.lease.assert_open()
        if (self.closed or self.path.is_symlink() or self.path.stat().st_nlink != 1
                or self.path.stat().st_size > 4096 or sha(self.path.read_bytes()) != self.digest
                or self.info['pid'] != os.getpid() or self.info['creation'] != creation_filetime()):
            raise RuntimeError('writer slot changed')

    def release(self, terminal, allowed, verified):
        self.check()
        saved = strict_json((self.run/'terminal.json').read_bytes())
        if (not verified or saved != terminal or not saved.get('all_job_processes_stopped')
                or saved.get('stop_reason') or saved.get('returncode') not in allowed
                or not saved.get('job_closed')):
            raise RuntimeError('terminal cannot close the active slot')
        self.path.rename(self.run/'released-owner.json')
        self.closed = True
        self.lease.close()

    def retain(self):
        self.lease.close()


class Output:
    """One reader per pipe. Keep at most 128 protocol messages and 16 KiB text."""
    def __init__(self, stream, protocol):
        self.stream = stream
        self.channel = queue.Queue(128)
        self.protocol = protocol
        self.error = None
        self.tail = bytearray()
        self.size = 0
        self.reader = threading.Thread(target=self.read, daemon=True)
        self.reader.start()

    def read(self):
        try:
            with self.stream as f:
                while True:
                    chunk = f.readline(LINE_LIMIT+1) if self.protocol else f.read(4096)
                    if not chunk:
                        break
                    self.size += len(chunk)
                    if self.protocol:
                        if len(chunk) > LINE_LIMIT or not chunk.endswith(b'\n'):
                            raise ValueError('bad protocol framing')
                        msg = strict_json(chunk)
                        if not isinstance(msg, dict):
                            raise ValueError('expected a JSON object')
                        self.channel.put_nowait(msg)
                    else:
                        self.tail.extend(chunk)
                        del self.tail[:-16384]
        except BaseException as exc:
            self.error = repr(exc)[:512]

    def finish(self):
        self.reader.join(3)
        if self.reader.is_alive():
            self.error = 'reader failed to close'
        return {'bytes':self.size, 'tail':self.tail.decode('utf-8', 'replace'),
                'reader_error':self.error}


def decide(*, free, written, elapsed, write_stop=WRITE_STOP, timeout=WALL):
    if type(free) is not int or min(free, written, elapsed) < 0:
        raise ValueError('invalid resource counters')
    if free <= EARLY_FREE:
        return 'low_space'
    if written >= write_stop:
        return 'job_write_limit'
    if elapsed >= timeout:
        return 'time_limit'
    return None


def environment(run):
    env = os.environ.copy()
    for key in ('TEMP', 'TMP', 'TMPDIR', 'JOBLIB_TEMP_FOLDER'):
        env[key] = str(run)
    for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS',
                'NUMEXPR_NUM_THREADS', 'BLIS_NUM_THREADS', 'RAYON_NUM_THREADS'):
        env[key] = '1'
    for key in ('PYTHONPATH', 'PYTHONHOME', 'PYTHONSTARTUP', 'MATLABPATH'):
        env.pop(key, None)
    env.update(PYTHONDONTWRITEBYTECODE='1', MPLCONFIGDIR=str(run/'mpl'),
               XDG_CACHE_HOME=str(run/'cache'))
    return env


def supervise(slot, cmd, contract, checkpoint_root, *, on_message=None, extra=None,
              timeout=WALL, write_stop=WRITE_STOP, started=None):
    """The only worker command must wait on the first line of stdin.

    Callers pass a pre-reviewed fixed argument vector and validate all output
    before releasing the global slot. No process is resumed after failure.
    """
    slot.check()
    run = slot.run
    out = local(run/'out.json', slot.home)
    root = local(checkpoint_root, slot.home, already=True)
    if (not 0 < timeout <= WALL or not 0 < write_stop <= WRITE_STOP or
            not (isinstance(cmd, list) and Path(cmd[0]).is_absolute()) or
            os.path.lexists(out) or os.path.lexists(str(out)+'.partial')):
        raise ValueError('invalid limits, command or output')
    start = time.perf_counter() if started is None else started
    if start > time.perf_counter() or time.perf_counter()-start > timeout:
        raise ValueError('guard clock not current')
    first = shutil.disk_usage(slot.home).free
    if first <= EARLY_FREE+WRITE_STOP:
        raise OSError('insufficient starting margin')
    env = environment(run)
    if extra:
        env.update(extra)
    stdout = stderr = job = proc = None
    done = threading.Event()
    assigned = False
    result = dict(schema='bounded-job-v2', started=utc(), returncode=None, stop_reason=None,
                  initial_free_bytes=first, minimum_free_bytes=first, max_write_bytes=0,
                  job_closed=False, all_job_processes_stopped=False, handshakes=0,
                  write_limit=write_stop, seconds_limit=timeout, poll_seconds=POLL,
                  hard_quota=False, paper_pass=False, contract=contract,
                  command_digest=sha(encode(cmd)), errors=[])
    owner = None
    watcher = None
    def fail(reason, error=None):
        result['stop_reason'] = result['stop_reason'] or reason
        if error is not None and len(result['errors']) < 4:
            result['errors'].append(repr(error)[:1024])

    def sample():
        info = _query_job(job)
        b = info['write_transfer_bytes']
        if type(b) is not int or b < result['max_write_bytes']:
            raise ValueError('nonmonotone Job write counter')
        result['max_write_bytes'] = b
        free = shutil.disk_usage(slot.home).free
        result['minimum_free_bytes'] = min(result['minimum_free_bytes'], free)
        reason = decide(free=free, written=b, elapsed=time.perf_counter()-start,
                        timeout=timeout, write_stop=write_stop)
        if reason:
            fail(reason)
        return info['active_processes']

    def monitor():
        # The watchdog continues even while the main thread checks a proposal.
        while not done.is_set():
            try:
                sample()
                slot.check()
            except BaseException as exc:
                fail('accounting_or_slot_failure', exc)
            if result['stop_reason']:
                try:
                    _terminate_job(job)
                except BaseException as exc:
                    fail('terminate_failed', exc)
                return
            done.wait(POLL)

    def send(packet):
        wire = encode(packet)+b'\n'
        if len(wire) > 8192 or result['stop_reason']:
            raise RuntimeError('message refused')
        slot.check()
        _running_bound(proc, job, owner['pid'], owner['creation_filetime'])
        proc.stdin.write(wire)
        proc.stdin.flush()

    def dispatch(msg):
        if msg.get('event'):
            _running_bound(proc, job, owner['pid'], owner['creation_filetime'])
        ack = on_message(msg, owner)
        if ack is not None:
            send(ack)
            result['handshakes'] += 1

    try:
        job = WindowsKillOnCloseJob()
        # DETACHED_PROCESS suppresses the console and its transient conhost child.
        # All three communication handles are explicit pipes.
        proc = subprocess.Popen(cmd, env=env, cwd=run, creationflags=0x00000008,
                                stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        job.assign(proc)
        assigned = True
        created = _creation_filetime(proc)
        _running_bound(proc, job, proc.pid, created)
        result.update(pid=proc.pid, creation_filetime=created)
        stdout = Output(proc.stdout, on_message is not None)
        stderr = Output(proc.stderr, False)
        owner = dict(schema='case13-guard-owner-v1', pid=proc.pid, creation_filetime=created,
                     token=secrets.token_hex(32), output=str(out), checkpoint_root=str(root),
                     contract_sha256=contract)
        if sample() != 1:
            raise RuntimeError('worker must be the only process before admission')
        watcher = threading.Thread(target=monitor, daemon=True)
        watcher.start()
        send(owner)
        while proc.poll() is None:
            if result['stop_reason']:
                break
            if stdout.error or stderr.error:
                raise RuntimeError(stdout.error or stderr.error)
            if on_message:
                try:
                    msg = stdout.channel.get(timeout=.05)
                except queue.Empty:
                    continue
                dispatch(msg)
            else:
                time.sleep(.05)
    except BaseException as exc:
        fail('supervision_failure', exc)
    finally:
        done.set()
        if watcher is not None and watcher.ident is not None:
            watcher.join(3)
            if watcher.is_alive():
                fail('watchdog_unresponsive')
        try:
            if proc is not None:
                if proc.stdin:
                    try:
                        proc.stdin.close()
                    except OSError as exc:
                        fail('pipe_close_failure', exc)
                active = _query_job(job)['active_processes'] if assigned else 0
                if active and not result['stop_reason'] and proc.poll() is not None:
                    # Windows can deliver the root exit just before Job accounting catches up.
                    deadline = min(start+timeout, time.monotonic()+1.)
                    while active and time.monotonic() < deadline:
                        time.sleep(.025)
                        active = sample()
                        if result['stop_reason']:
                            break
                if active or proc.poll() is None:
                    if not result['stop_reason']:
                        fail('live_descendant_after_exit')
                    if assigned:
                        _terminate_job(job)
                    else:
                        proc.kill()
                result['returncode'] = proc.wait(timeout=10)
                if assigned:
                    limit = time.monotonic()+10
                    while _query_job(job)['active_processes'] and time.monotonic() < limit:
                        time.sleep(.05)
                    result['all_job_processes_stopped'] = sample() == 0
                    if not result['all_job_processes_stopped']:
                        fail('unknown_tree_status')
        except BaseException as exc:
            fail('termination_or_status_failure', exc)
            if proc is not None and not assigned:
                try:
                    proc.kill()
                    proc.wait(5)
                except BaseException as extra_error:
                    fail('unassigned_process_unknown', extra_error)
        finally:
            if job is not None:
                try:
                    job.close()
                    result['job_closed'] = True
                except BaseException as exc:
                    fail('job_close_failure', exc)
        for name, reader in [('stdout',stdout), ('stderr',stderr)]:
            if reader is not None:
                result[name] = reader.finish()
                if reader.error:
                    fail('pipe_read_failure', reader.error)
        if stdout and on_message and not result['stop_reason']:
            try:
                while not stdout.channel.empty():
                    dispatch(stdout.channel.get_nowait())
            except BaseException as exc:
                fail('trailing_protocol_error', exc)
        result.update(ended=utc(), elapsed=time.perf_counter()-start,
                      final_free_bytes=shutil.disk_usage(slot.home).free)
        emit(run/'terminal.json', result)
    return result
