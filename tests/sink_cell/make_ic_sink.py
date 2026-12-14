#!/usr/bin/env python3
"""Write ic_sink_indi for a tests/sink_cell namelist.

    python3 make_ic_sink.py <namelist> <output file>

For condinit_kind='sis': one sink at rest at the sphere centre holding the SIS mass
inside the flat core that is not in the gas, (4/3) A c_s^2 r_core / G, so that
M(<r) = 2 A c_s^2 r / G outside r_core (see patch/condinit.f90). Any other case:
no sinks (two comment lines; pm/init_sink.f90 needs the file on a fresh start).
c_s^2 = T_eos/mu_gas/scale_T2 with scale_T2 = mH/kB*(units_length/units_time)^2 and the
constants of amr/constants.f90, as in amr/units.f90. analyze.py checks the result against
the value condinit writes to sinktest_ic.txt.
Format: the non-INDIVIDUAL_SINK_STARS read in pm/init_sink.f90,
'(I10,21(A1,ES21.10),A1,I10)': id, m, x(3), v(3), l(3), tform, acc_rate, del_mass,
rho_gas, c2, eps, v_gas(3), mbh, dmf, level.
"""
import re, sys

MH = 1.6738233e-24   # amr/constants.f90
KB = 1.3806490e-16


def nml_values(path):
    v = {}
    for line in open(path):
        line = line.split('!')[0].strip()
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.+)$", line)
        if m:
            v[m.group(1).lower()] = m.group(2).strip().strip("'\"")
    return v


def num(s):
    return float(s.lower().replace('d', 'e'))


def main(nml, out):
    v = nml_values(nml)
    header = '# id,msink,x,y,z,vx,vy,vz,lx,ly,lz,tform,acc_rate,del_mass,rho_gas,cs**2,etherm,vx_gas,vy_gas,vz_gas,mbh,dmfsink,level\n'
    if v.get('condinit_kind') != 'sis':
        open(out, 'w').write('# no initial sinks\n# no initial sinks\n')
        return
    boxlen = num(v.get('boxlen', '1.0'))
    levelmax = int(v['levelmax'])
    lsink = int(v.get('nlevelmax_sink', '0')) or levelmax
    ir_cloud = int(v.get('ir_cloud', '4'))
    A = num(v.get('sis_a', '1.0'))
    rcore = num(v.get('sis_rcore', '0.0'))
    if rcore <= 0:
        rcore = ir_cloud * boxlen * 0.5**lsink
    scale_v = num(v['units_length']) / num(v['units_time'])
    scale_T2 = MH / KB * scale_v**2
    cs2 = num(v.get('t_eos', '10.0')) / num(v.get('mu_gas', '1.0')) / scale_T2
    m0 = 4.0 / 3.0 * A * cs2 * rcore
    c = [num(v.get(k, '-1')) for k in ('xc_sph', 'yc_sph', 'zc_sph')]
    c = [x if x >= 0 else 0.5 * boxlen for x in c]
    vals = [m0, *c, 0, 0, 0, 0, 0, 0, 0.0, 0.0, 0.0, 0.0, cs2, 0.0, 0, 0, 0, m0, m0]
    assert len(vals) == 21
    line = '%10d' % 1 + ''.join(',%21.10E' % x for x in vals) + ',%10d' % levelmax
    open(out, 'w').write(header + '# central sink of the SIS test (make_ic_sink.py)\n' + line + '\n')
    print(f'make_ic_sink: c_s^2={cs2:.6e} r_core={rcore:.6e} central sink mass={m0:.6e} at {c}')


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
