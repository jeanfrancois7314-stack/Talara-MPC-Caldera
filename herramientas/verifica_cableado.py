#!/usr/bin/env python3
"""Verificador ESTATICO del cableado de build_simulink_ordenado.m (no necesita Simulink).
Lee las llamadas blk/inp/outp/sub/lin del .m y comprueba, nivel por nivel:
  - que cada puerto citado exista (segun el numero de entradas/salidas del bloque),
  - que cada entrada reciba exactamente UNA linea,
  - que no queden salidas sin usar (aviso).
Uso: python3 verifica_cableado.py build_simulink_ordenado.m"""
import re, sys
src = open(sys.argv[1], encoding='utf-8').read()
funcs = {}
for m in re.finditer(r'^function\s+(?:\w+\s*=\s*)?(\w+)\(([^)]*)\)(.*?)(?=^function\s|\Z)', src, re.S | re.M):
    funcs[m.group(1)] = m.group(3)

def args(s):  # separa argumentos de primer nivel, respetando comillas y corchetes
    out, cur, d, q = [], '', 0, False
    for ch in s:
        if ch == "'" : q = not q
        if not q:
            if ch in '([': d += 1
            if ch in ')]': d -= 1
            if ch == ',' and d == 0: out.append(cur.strip()); cur = ''; continue
        cur += ch
    out.append(cur.strip()); return out
def lit(a): return a.strip().strip("'")

def ports(tipo, p):
    t = tipo
    if t.endswith('Sum'):  return len(lit(p.get('Inputs', "'++'")).replace('|', '')), 1
    if t.endswith('Product'): return len(lit(p.get('Inputs', "'**'"))), 1
    if t.endswith('/Mux'): return int(lit(p.get('Inputs', "'2'"))), 1
    if t.endswith('/Demux'):
        o = lit(p.get('Outputs', "'2'")); n = len(o.strip('[]').split()) if '[' in o else int(o); return 1, n
    if 'Multiport' in t:  return int(lit(p['Inputs'])) + 1, 1
    if t.endswith('/Constant') or t.endswith('/Step'): return 0, 1
    if t.endswith('/Scope'): return int(lit(p.get('NumInputPorts', "'1'"))), 0
    if t.endswith('To Workspace'): return 1, 0
    return 1, 1

# subsistema -> funcion que lo construye
def scan(fname, path):
    body = funcs[fname]; B = {}; err = 0
    for ln in body.splitlines():
        ln = ln.split('%')[0] if "'%" not in ln else ln
        m = re.match(r"\s*blk\(s,\s*(.*)\)\s*;?\s*$", ln)
        if m:
            a = args(m.group(1)); tipo, nom = lit(a[0]), lit(a[1]); p = dict(zip([lit(x) for x in a[3::2]], a[4::2]))
            B[nom] = ports(tipo, p); continue
        m = re.match(r"\s*inp\(s,\s*'([^']+)'", ln)
        if m: B[m.group(1)] = (0, 1); continue
        m = re.match(r"\s*outp\(s,\s*'([^']+)'", ln)
        if m: B[m.group(1)] = (1, 0); continue
        m = re.match(r"\s*sub\((?:s|mdl),\s*'([^']+)'.*?construir_(\w+)\(", ln)
        if m:
            sf = 'construir_' + m.group(2); sub = scan(sf, path + '/' + m.group(1))
            B[m.group(1)] = (sub[0], sub[1]); continue
    return B, None
sys.setrecursionlimit(100)
results = {}
def run(fname, path):
    body = funcs[fname]; B = {}; L = []
    for ln in body.splitlines():
        m = re.match(r"\s*blk\(s,\s*(.*)\)\s*;?\s*(%.*)?$", ln)
        if m:
            a = args(m.group(1)); tipo, nom = lit(a[0]), lit(a[1]); p = dict(zip([lit(x) for x in a[3::2]], a[4::2]))
            B[nom] = ports(tipo, p); continue
        m = re.match(r"\s*inp\(s,\s*'([^']+)'", ln)
        if m: B[m.group(1)] = (0, 1); continue
        m = re.match(r"\s*outp\(s,\s*'([^']+)'", ln)
        if m: B[m.group(1)] = (1, 0); continue
        m = re.search(r"\bsub\((?:s|mdl),\s*'([^']+)'.*?construir_(\w+)\(", ln)
        if m:
            ni, no = run('construir_' + m.group(2), path + '/' + m.group(1)); B[m.group(1)] = (ni, no); continue
        m = re.match(r"\s*lin\((?:s|mdl),\s*'([^']+)',\s*'([^']+)'\)", ln)
        if m: L.append((m.group(1), m.group(2)))
    nerr = 0; usado_in = {}; usado_out = {}
    for a, b in L:
        (bs, ps), (bd, pd) = a.rsplit('/', 1), b.rsplit('/', 1)
        ps, pd = int(ps), int(pd)
        if bs not in B: print(f'  ERROR [{path}] bloque origen inexistente: {a}'); nerr += 1; continue
        if bd not in B: print(f'  ERROR [{path}] bloque destino inexistente: {b}'); nerr += 1; continue
        if ps > B[bs][1] or ps < 1: print(f'  ERROR [{path}] salida inexistente: {a} (tiene {B[bs][1]})'); nerr += 1
        if pd > B[bd][0] or pd < 1: print(f'  ERROR [{path}] entrada inexistente: {b} (tiene {B[bd][0]})'); nerr += 1
        usado_in[(bd, pd)] = usado_in.get((bd, pd), 0) + 1; usado_out[(bs, ps)] = 1
    for n, (ni, no) in B.items():
        for k in range(1, ni + 1):
            c = usado_in.get((n, k), 0)
            if c != 1: print(f'  ERROR [{path}] entrada {k} de {n}: {c} lineas'); nerr += 1
        for k in range(1, no + 1):
            if (n, k) not in usado_out: print(f'  aviso [{path}] salida {k} de {n} sin usar')
    ni = sum(1 for n, v in B.items() if v == (0, 1) and re.search(r"inp\(s,\s*'%s'" % re.escape(n), body))
    no = sum(1 for n, v in B.items() if v == (1, 0) and re.search(r"outp\(s,\s*'%s'" % re.escape(n), body))
    results[path] = (len(B), len(L), nerr)
    return ni, no
run('build_simulink_ordenado', 'modelo')
tot = 0
for k, (nb, nl, ne) in results.items():
    print(f'{k:45s} bloques {nb:3d}  lineas {nl:3d}  errores {ne}'); tot += ne
print('TOTAL errores de cableado:', tot)
sys.exit(1 if tot else 0)
