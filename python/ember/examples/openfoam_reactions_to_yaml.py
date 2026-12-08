#!/usr/bin/python
"""
Cantera yaml with the reactions of an OpenFOAM 'reactions' file (OpenFOAM 5,
SI units: kmol, m^3, s, Ta [K]) and the species, thermo and transport of a
base yaml (all OpenFOAM species must be in it; extra base species are kept,
inert).

    python openfoam_reactions_to_yaml.py <OpenFOAM reactions> <base.yaml> <out.yaml>

Used for opt-compact-mech-OF2_CombSymp26_FeTransp.yaml: reactions of the
OpenFOAM jet cases CombSymp_26_OF_PCwiek_LIGHT/*/constant/reactions (81, the
same in all cases), species of opt-compact-mech-OF2_OFkinetics_FeTransp.yaml.
"""
import re
import sys
import cantera as ct
import json

ofFile, baseFile, outFile = sys.argv[1:4]
txt = open(ofFile).read().split('\nreactions', 1)[1]

def block(body, name):
    m = re.search(r'\b%s\s*\{([^{}]*(?:\{[^{}]*\}[^{}]*)*)\}' % name, body)
    return m.group(1) if m else None

def num(body, key):
    return float(re.search(r'\b%s\s+([-\d.eE+]+);' % key, body).group(1))

def arrhenius(body):
    return {'A': num(body, 'A'), 'b': num(body, 'beta'), 'Ea': num(body, 'Ta') * ct.gas_constant}

def efficiencies(body):
    pairs = re.findall(r'\((\S+)\s+([-\d.eE+]+)\)', body)
    return {s: float(e) for s, e in pairs if float(e) != 1.0}

def side(s):
    # '5CO' -> '5 CO' (Cantera needs the space after a coefficient)
    return ' + '.join(re.sub(r'^(\d+\.?\d*)(?=[A-Za-z])', r'\1 ', t.strip()) for t in s.split('+'))

reactions = []
for name, body in re.findall(r'(un-named-reaction-\d+)\s*\{([^{}]*(?:\{[^{}]*(?:\{[^{}]*\}[^{}]*)*\}[^{}]*)*)\}', txt):
    typ = re.search(r'type\s+(\S+);', body).group(1)
    lhs, rhs = re.search(r'reaction\s+"([^"]+)"', body).group(1).split('=')
    arrow = ' <=> ' if typ.startswith('reversible') else ' => '
    kind = typ.replace('irreversible', '').replace('reversible', '')
    r = {}
    if kind == 'ArrheniusReaction':
        r['equation'] = side(lhs) + arrow + side(rhs)
        r['rate-constant'] = arrhenius(body)
    elif kind == 'thirdBodyArrheniusReaction':
        r['equation'] = side(lhs) + ' + M' + arrow + side(rhs) + ' + M'
        r['type'] = 'three-body'
        r['rate-constant'] = arrhenius(body)
        r['efficiencies'] = efficiencies(body)
    elif kind in ('ArrheniusTroeFallOffReaction', 'ArrheniusLindemannFallOffReaction'):
        r['equation'] = side(lhs) + ' (+M)' + arrow + side(rhs) + ' (+M)'
        r['type'] = 'falloff'
        r['low-P-rate-constant'] = arrhenius(block(body, 'k0'))
        r['high-P-rate-constant'] = arrhenius(block(body, 'kInf'))
        if 'Troe' in kind:
            F = block(body, 'F')
            r['Troe'] = {'A': num(F, 'alpha'), 'T3': num(F, 'Tsss'), 'T1': num(F, 'Ts'), 'T2': num(F, 'Tss')}
        r['efficiencies'] = efficiencies(block(body, 'thirdBodyEfficiencies'))
    else:
        raise ValueError('%s: %s' % (name, typ))
    if not r.get('efficiencies', True):
        del r['efficiencies']
    r['note'] = name
    reactions.append(r)

# same reactants and products (and kind) twice: Cantera needs 'duplicate'
def key(r):
    eq = r['equation'].replace(' (+M)', '').replace(' + M', '')
    lhs, rhs = re.split(' <?=> ', eq)
    return (r.get('type'), tuple(sorted(lhs.split(' + '))), tuple(sorted(rhs.split(' + '))))
keys = [key(r) for r in reactions]
for r, k in zip(reactions, keys):
    if keys.count(k) > 1:
        r['duplicate'] = True

# base yaml (SI default units: kmol, m, J/kmol) up to its reactions, then these
head = open(baseFile).read().split('\nreactions:', 1)[0]
with open(outFile, 'w') as f:
    f.write(head.rstrip() + '\n\nreactions:  # from %s\n' % ofFile)
    for r in reactions:
        f.write('- ' + json.dumps(r) + '\n')  # JSON is valid flow-style YAML
gas = ct.Solution(outFile)
print('%d reactions from %s, %d species from %s -> %s' % (
    gas.n_reactions, ofFile, gas.n_species, baseFile, outFile))
