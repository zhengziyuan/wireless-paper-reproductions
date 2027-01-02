"""Check the distributed records, all linear witnesses and seven alternatives."""
import json

import after
import bounded
import correction
import direction_probe
import guard_check
import proof_check
from angle_inputs import HERE,read,require
from angle_review import encode


def verify():
    source = read(HERE/'replay.json')
    physical = proof_check.verify()
    saved = source['python']['verified']
    for key in ('states','probes','certificates','contacts','changed_flags'):
        require(physical[key]==saved[key],'published '+key)
    replay = physical['field_replay']
    require(replay['valid']==saved['field_replay']['valid'],'admitted probes')
    require(replay['min_unused_bridge_cosine']>.03,'unused beam columns away from current edges')
    result = guard_check.process(HERE)
    motion = direction_probe.run()
    first = correction.process()
    final = bounded.process()
    proofs = after.process()
    require(first['clear']==source['supplement']['by_stage'][1] and
            final['clear']==sum(source['supplement']['by_stage'][1:]),'paired MATLAB acceptance')
    require(source['supplement']['unchanged']==physical['states'],'original native states')
    return dict(archived=physical,checked_variants=result['local_with_box'],
                coupled_angles=motion,reduced_corrections=first,shifted_total=final,
                new_certificates=proofs)


if __name__=='__main__':
    print(json.dumps(json.loads(encode(verify())),indent=2))
