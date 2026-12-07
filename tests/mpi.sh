#!/bin/sh
# MPI pipeline along zeta (tests/regression.deck, 4 steps):
#   1. the pipelined step on one rank (GEMPIC_PIPELINE=1) is identical to the serial step
#   2. 2, 3 and 4 ranks agree with the serial run (to rounding: 1e-6 relative)
#   3. checkpoint on 3 ranks, restart on 2 ranks / serially; wall-time stop on 3 ranks
#   4. free-hand zeta and z grids (tests/flexgrid.deck): 3 ranks agree with the serial run
#   5. hybrid: 2 ranks x 2 OpenMP threads (backend = openmp) agree with the serial run, also with
#      field ionization (tests/ionization_N.deck) and a beam-dominated undulator run
#   6. (python3 with numpy and h5py) a laser from a LASY file fed through the absorber layer
#      (laser.inject = boundary) and the LASY export (output.lasy): 3 ranks = serial
#   7. mean-field beam push (numerics.beam_field = mean): the pipelined step on one rank is identical to the
#      serial step, 2-4 ranks agree with it, also across a checkpoint (regression deck: wake, trapping,
#      absorber; beam filter 2); the intense beam in a planar undulator at dz = lambda_u/16
#      (benchmarks/harmonics/fel.deck, the beam spans the 3 blocks): 3 ranks = serial
#   8. the march of the blocks on the device (Engine::marchBlock; GPU emulation build, or a CUDA build with a
#      GPU): 1-3 ranks, the mean-field push and the free-hand grids agree with the serial run, also with the
#      per-step diagnostics computed during the next step (steps without output)
#   9. metal wall (tests/wall.deck): steep narrowing and widening tubes on 3 ranks (also on the device) = serial
#  10. dielectric-lined tube (tests/dielectric_dwa.deck), offset bunch: 1 rank pipelined, 3 ranks (also on the
#      device) = serial
#  11. bound electrons with ionization (tests/bound_ionize.deck): 1 rank pipelined, 3 ranks (2 on the device) = serial
#  12. plasma density n(r, z) from a file (plasma.density_file; every rank reads the file and loads its block):
#      1 rank pipelined = serial (identical), 3 ranks (also on the device) and a 3 -> 2 rank restart = serial
#  13. analytic laser pulses (tests/analytic_inject.deck: a side pulse ionizes a dopant in a beam-driven wake, a
#      pulse along -z crosses the driver): 1 rank pipelined = serial (identical), 3 ranks (also on the device) = serial
#  14. ionization electrons from a short dopant layer with numerics.trap_gamma_ion = 0 and ionized_source_weight
#      (tests/analytic_inject.deck with an own He+ profile at z = 4 ... 6 um): 1 rank pipelined = serial (identical),
#      3 ranks (also on the device) = serial
# usage: sh tests/mpi.sh <gempic_rz> <compare_columns> <mpiexec> [extra mpiexec flags]
set -e
abspath() { (cd "$(dirname "$1")" && echo "$(pwd)/$(basename "$1")"); }
EXE=$(abspath "$1"); CMP=$(abspath "$2"); MPIEXEC=${3:-mpirun}; shift 3 2>/dev/null || true
FLAGS="$*"
if [ "$(id -u)" = 0 ]; then  # Open MPI refuses to run as root without these (other MPIs ignore them)
  export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
fi
# Open MPI: allow more ranks than cores (the test uses up to 4 ranks)
if $MPIEXEC --version 2>&1 | grep -qiE "open mpi|openrte|open-mpi"; then FLAGS="$FLAGS --oversubscribe"; fi
run() { np=$1; shift; $MPIEXEC $FLAGS -n $np "$EXE" "$@"; }  # -n: mpirun and srun (srun reads -np as "-n p")
runx() { np=$1; x=$2; shift 2; $MPIEXEC $FLAGS -n $np "$x" "$@"; }  # with another executable
SRC=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
cd "$WORK"
DECK="$SRC/tests/regression.deck"
C="numerics.backend=serial output.every=1 output.map_stride=8 grid.z_end=160k0^-1"
compare() {  # <dir> <tolerances>
  for f in axis_00002.txt axis_00004.txt map_00004.txt bunches.txt; do "$CMP" ser/$f $1/$f $2 $3; done
}
"$EXE" "$DECK" $C output.dir=ser > ser.log
GEMPIC_PIPELINE=1 "$EXE" "$DECK" $C output.dir=p1 > p1.log
compare p1 0 0
for np in 2 3 4; do
  run $np "$DECK" $C output.dir=mp$np > mp$np.log
  compare mp$np 1e-6 1e-9
done
run 3 "$DECK" $C output.dir=ck grid.z_end=80k0^-1 output.checkpoint_every=2 > ck1.log
run 2 "$DECK" $C output.dir=ck output.checkpoint_every=2 --restart latest > ck2.log
compare ck 1e-6 1e-9
cp -r ck ck_serial && "$EXE" "$DECK" $C output.dir=ck_serial --restart ck_serial/checkpoint_00004.h5 grid.z_end=200k0^-1 > cks.log
# mean-field beam push: second push of step k at the start of step k+1 (meanPhase in pipeline.cpp)
MN="$C numerics.beam_field=mean numerics.beam_filter=2"
"$EXE" "$DECK" $MN output.dir=mser > mser.log
grep -q "beam field mean" mser.log
GEMPIC_PIPELINE=1 "$EXE" "$DECK" $MN output.dir=mp1 > mp1.log
for f in axis_00002.txt axis_00004.txt map_00004.txt bunches.txt; do "$CMP" mser/$f mp1/$f 0 0; done
for np in 2 3 4; do
  run $np "$DECK" $MN output.dir=mmp$np > mmp$np.log
  for f in axis_00002.txt axis_00004.txt map_00004.txt bunches.txt; do "$CMP" mser/$f mmp$np/$f 1e-6 1e-9; done
done
run 3 "$DECK" $MN output.dir=mck grid.z_end=80k0^-1 output.checkpoint_every=2 > mck1.log
run 2 "$DECK" $MN output.dir=mck output.checkpoint_every=2 --restart latest > mck2.log
for f in axis_00004.txt map_00004.txt bunches.txt; do "$CMP" mser/$f mck/$f 1e-6 1e-9; done
FD="$SRC/benchmarks/harmonics/fel.deck"
FO="numerics.backend=serial grid.z_end=1cm grid.dzeta=1.328nm bunch.macroparticles=24000 output.format=text output.every=100000"
"$EXE" "$FD" $FO output.dir=fel_ser > fel_ser.log
run 3 "$FD" $FO output.dir=fel_mp3 > fel_mp3.log
for f in fel.txt bunches.txt; do "$CMP" fel_ser/$f fel_mp3/$f 1e-6 1e-12; done
echo "  mean-field beam push: 1 rank pipelined = serial, 2-4 ranks and a 3 -> 2 rank restart agree"
# free-hand zeta and z grids (tests/flexgrid.deck) on 3 ranks
F="numerics.backend=serial output.map_stride=8"
"$EXE" "$SRC/tests/flexgrid.deck" $F output.dir=fser > fser.log
run 3 "$SRC/tests/flexgrid.deck" $F output.dir=fmp3 > fmp3.log
for f in axis_00004.txt map_00004.txt bunches.txt; do "$CMP" fser/$f fmp3/$f 1e-6 1e-9; done
# hybrid MPI + OpenMP threads (not in a CUDA build: there the parallel backend is cuda, which is not combined
# with MPI; the pure-MPI parts above cover the pipeline)
if "$EXE" "$DECK" numerics.backend=openmp --check > hycheck.log 2>&1; then
H="numerics.backend=openmp output.every=1 output.map_stride=8 grid.z_end=160k0^-1"
OMP_NUM_THREADS=2 run 2 "$DECK" $H output.dir=hy > hy.log
grep -q "openmp on 2 MPI ranks, 2 threads per rank" hy.log
compare hy 1e-6 1e-9
N="output.every=1 grid.z_end=6k0^-1"
"$EXE" "$SRC/tests/ionization_N.deck" $N numerics.backend=serial output.dir=nser > nser.log
OMP_NUM_THREADS=2 run 2 "$SRC/tests/ionization_N.deck" $N numerics.backend=openmp output.dir=nhy > nhy.log
for f in ionization.txt axis_00006.txt; do "$CMP" nser/$f nhy/$f 1e-6 1e-12; done
U="grid.z_end=10mm bunch.macroparticles=20000"  # numerics.beam_field = mean (the default with undulators)
"$EXE" "$SRC/tests/undulator.deck" $U numerics.backend=serial output.dir=user output.format=text > user.log
OMP_NUM_THREADS=2 run 2 "$SRC/tests/undulator.deck" $U numerics.backend=openmp output.dir=uhy output.format=text > uhy.log
for f in bunches.txt fel.txt; do "$CMP" user/$f uhy/$f 1e-6 1e-12; done
else
  echo "  hybrid MPI + OpenMP part skipped: no openmp backend in this build (CUDA build)"
fi
# the march of the blocks on the device (Engine::marchBlock): the GPU code paths emulated on CPU threads
# (gempic_rz_gpuemu of this build, GEMPIC_PIPELINE_ENGINE=1), or a CUDA build on its GPU(s)
DEV=""
if [ -x "$(dirname "$EXE")/gempic_rz_gpuemu" ]; then
  DEV="$(dirname "$EXE")/gempic_rz_gpuemu"; DB="numerics.backend=openmp"; export GEMPIC_PIPELINE_ENGINE=1
elif "$EXE" "$DECK" numerics.backend=cuda --check > devcheck.log 2>&1 && command -v nvidia-smi > /dev/null; then
  DEV="$EXE"; DB="numerics.backend=cuda"
fi
if [ -n "$DEV" ]; then
  E="output.every=1 output.map_stride=8 grid.z_end=160k0^-1 $DB"
  GEMPIC_PIPELINE=1 "$DEV" "$DECK" $E output.dir=d1 > d1.log
  compare d1 1e-6 1e-9
  for np in 2 3; do
    OMP_NUM_THREADS=2 runx $np "$DEV" "$DECK" $E output.dir=d$np > d$np.log
    compare d$np 1e-6 1e-9
  done
  OMP_NUM_THREADS=2 runx 3 "$DEV" "$DECK" $E numerics.beam_field=mean numerics.beam_filter=2 output.dir=dm > dm.log
  for f in axis_00002.txt axis_00004.txt map_00004.txt bunches.txt; do "$CMP" mser/$f dm/$f 1e-6 1e-9; done
  # steps without output: the diagnostics of a level are computed on a host thread during the next step
  OMP_NUM_THREADS=2 runx 3 "$DEV" "$DECK" $E output.every=3 output.dir=da > da.log
  for f in axis_00004.txt bunches.txt; do "$CMP" ser/$f da/$f 1e-6 1e-9; done
  OMP_NUM_THREADS=2 runx 2 "$DEV" "$DECK" $E output.every=0 numerics.beam_field=mean numerics.beam_filter=2 \
    output.dir=dam > dam.log
  for f in axis_00004.txt bunches.txt; do "$CMP" mser/$f dam/$f 1e-6 1e-9; done
  OMP_NUM_THREADS=2 runx 3 "$DEV" "$SRC/tests/flexgrid.deck" $DB output.map_stride=8 output.dir=dfx > dfx.log
  for f in axis_00004.txt map_00004.txt bunches.txt; do "$CMP" fser/$f dfx/$f 1e-6 1e-9; done
  unset GEMPIC_PIPELINE_ENGINE
  echo "  device march of the blocks ($DB): 1-3 ranks, mean-field push, free-hand grids, diagnostics during the"
  echo "  next step = serial"
else
  echo "  device march of the blocks skipped: no GPU emulation build and no GPU"
fi
# metal wall (tests/wall.deck): steep narrowing and widening tubes (the wall crosses a face every ~4 steps), the
# sloped-wall E_z and the field continued into the opened annulus: 3 ranks = serial, also on the device
for wl in "12 9" "9 12"; do
  sed "s/^wall.*/wall { z_points = 0 0.3 mm; r_points = $wl um }/" "$SRC/tests/wall.deck" > wall.deck
  WL="grid.z_end=0.3mm laser.waist=3.5um output.every=60 numerics.backend=serial"
  "$EXE" wall.deck $WL output.dir=wser > wser.log
  run 3 wall.deck $WL output.dir=wmp > wmp.log
  "$CMP" wser/map_00060.txt wmp/map_00060.txt 1e-6 1e-9
  if [ -n "$DEV" ]; then
    GEMPIC_PIPELINE_ENGINE=1 OMP_NUM_THREADS=2 runx 3 "$DEV" wall.deck $WL $DB output.dir=wdv > wdv.log
    "$CMP" wser/map_00060.txt wdv/map_00060.txt 1e-6 1e-9
  fi
done
echo "  metal wall, narrowing and widening tube: 3 ranks = serial$([ -n "$DEV" ] && echo ", also on the device")"
# dielectric (tests/dielectric_dwa.deck, shortened, offset bunch: m = 0 and the coupled m = 1 system): the running
# polarization currents cross the blocks in the F message, the corrected L of slice b in the R message
DW="grid.z_end=0.3mm grid.window_length=600um bunch.zeta_center=560um grid.m_max=1 bunch.x0=10um output.every=15     numerics.backend=serial"
"$EXE" "$SRC/tests/dielectric_dwa.deck" $DW output.dir=dser > dser.log
GEMPIC_PIPELINE=1 "$EXE" "$SRC/tests/dielectric_dwa.deck" $DW output.dir=dp1 > dp1.log
"$CMP" dser/axis_00015.txt dp1/axis_00015.txt 0 0
run 3 "$SRC/tests/dielectric_dwa.deck" $DW output.dir=dmp > dmp.log
for f in axis_00015.txt map_00015.txt; do "$CMP" dser/$f dmp/$f 1e-6 1e-9; done
if [ -n "$DEV" ]; then
  GEMPIC_PIPELINE_ENGINE=1 OMP_NUM_THREADS=2 runx 3 "$DEV" "$SRC/tests/dielectric_dwa.deck" $DW $DB output.dir=ddv > ddv.log
  for f in axis_00015.txt map_00015.txt; do "$CMP" dser/$f ddv/$f 1e-6 1e-9; done
fi
echo "  dielectric-lined tube, offset bunch: 1 rank pipelined, 3 ranks = serial$([ -n "$DEV" ] && echo ", also on the device")"
# bound electrons (tests/bound_ionize.deck: Rb, resonant excitation, ionization per level): the atoms of both levels at
# the block edge travel in the F message
BW="laser.a0=1e-3 grid.z_end=2um output.every=4 numerics.backend=serial"
"$EXE" "$SRC/tests/bound_ionize.deck" $BW output.dir=bser > bser.log
GEMPIC_PIPELINE=1 "$EXE" "$SRC/tests/bound_ionize.deck" $BW output.dir=bp1 > bp1.log
"$CMP" bser/axis_00004.txt bp1/axis_00004.txt 0 0
run 3 "$SRC/tests/bound_ionize.deck" $BW output.dir=bmp > bmp.log
for f in axis_00004.txt map_00004.txt; do "$CMP" bser/$f bmp/$f 1e-6 1e-9; done
if [ -n "$DEV" ]; then  # the medium on the device (2 ranks: the emulation build is slow when oversubscribed)
  GEMPIC_PIPELINE_ENGINE=1 OMP_NUM_THREADS=2 runx 2 "$DEV" "$SRC/tests/bound_ionize.deck" $BW $DB output.dir=bdv > bdv.log
  for f in axis_00004.txt map_00004.txt; do "$CMP" bser/$f bdv/$f 1e-6 1e-9; done
fi
echo "  bound electrons with ionization: 1 rank pipelined, 3 ranks = serial$([ -n "$DEV" ] && echo ", also on the device (2 ranks)")"
# plasma density n(r, z) from a text table (the profile of tests/density_file.sh, part 3)
awk 'BEGIN { print "# geometry = rz"; print "# columns = z[k0^-1] r[k0^-1] n"
  nz = split("0 400 1000", z, " "); nr = split("0 75 150 400", r, " ")
  for (i = 1; i <= nz; i++) for (j = 1; j <= nr; j++) {
    f = z[i] < 400 ? z[i] / 400 : 1; g = 0.6 + 0.8 * (r[j] < 75 ? r[j] / 75 : 1)
    printf "%g %g %.17g\n", z[i], r[j], f * g } }' > jet2d.txt
sed -e 's|^  z_points .*|  density_file  = jet2d.txt|' -e '/^  z_values /d' "$DECK" > jet.deck
"$EXE" jet.deck $C output.dir=jser > jser.log
grep -q "n(r, z) on 4 x 3 points" jser.log
GEMPIC_PIPELINE=1 "$EXE" jet.deck $C output.dir=jp1 > jp1.log
for f in axis_00002.txt axis_00004.txt map_00004.txt bunches.txt; do "$CMP" jser/$f jp1/$f 0 0; done
run 3 jet.deck $C output.dir=jmp > jmp.log
for f in axis_00002.txt axis_00004.txt map_00004.txt bunches.txt; do "$CMP" jser/$f jmp/$f 1e-6 1e-9; done
run 3 jet.deck $C output.dir=jck grid.z_end=80k0^-1 output.checkpoint_every=2 > jck1.log
run 2 jet.deck $C output.dir=jck output.checkpoint_every=2 --restart latest > jck2.log
for f in axis_00004.txt map_00004.txt bunches.txt; do "$CMP" jser/$f jck/$f 1e-6 1e-9; done
if [ -n "$DEV" ]; then
  GEMPIC_PIPELINE_ENGINE=1 OMP_NUM_THREADS=2 runx 3 "$DEV" jet.deck output.every=1 output.map_stride=8 \
    grid.z_end=160k0^-1 $DB output.dir=jdv > jdv.log
  for f in axis_00004.txt map_00004.txt bunches.txt; do "$CMP" jser/$f jdv/$f 1e-6 1e-9; done
fi
echo "  density n(r, z) from a file: 1 rank pipelined, 3 ranks, 3 -> 2 rank restart = serial$([ -n "$DEV" ] && echo ", also on the device")"
# analytic laser pulses: ionization by a side pulse along the march, freed electrons, beam push of the driver in a
# pulse along -z
AI="numerics.backend=serial"
"$EXE" "$SRC/tests/analytic_inject.deck" $AI output.dir=aser > aser.log
GEMPIC_PIPELINE=1 "$EXE" "$SRC/tests/analytic_inject.deck" $AI output.dir=ap1 > ap1.log
for f in axis_00020.txt map_00020.txt bunches.txt ionization.txt; do "$CMP" aser/$f ap1/$f 0 0; done
run 3 "$SRC/tests/analytic_inject.deck" $AI output.dir=amp > amp.log
for f in axis_00020.txt map_00020.txt bunches.txt ionization.txt; do "$CMP" aser/$f amp/$f 1e-6 1e-9; done
if [ -n "$DEV" ]; then
  GEMPIC_PIPELINE_ENGINE=1 OMP_NUM_THREADS=2 runx 3 "$DEV" "$SRC/tests/analytic_inject.deck" $AI $DB output.dir=adv > adv.log
  for f in axis_00020.txt map_00020.txt bunches.txt ionization.txt; do "$CMP" aser/$f adv/$f 1e-6 1e-9; done
fi
echo "  analytic laser pulses (ionization in the wake, beam push): 1 rank pipelined, 3 ranks = serial$([ -n "$DEV" ] && echo ", also on the device")"
# ionization electrons from a short source: per-level source table on every rank, ids of the level of birth
sed 's/^ion .*/ion He { element = He;  charge_state = 1;  ionization = adk;  profile = own;  density = 1e15 cm^-3;  r_max = 3 um;  mobile = false;  z_points = 4, 4.001, 5.999, 6 um;  z_values = 0, 1, 1, 0 }/' \
  "$SRC/tests/analytic_inject.deck" > short.deck
IT="numerics.backend=serial numerics.trap_gamma_ion=0 numerics.ionized_source_weight=true"
"$EXE" short.deck $IT output.dir=iser > iser.log
GEMPIC_PIPELINE=1 "$EXE" short.deck $IT output.dir=ip1 > ip1.log
for f in axis_00020.txt map_00020.txt bunches.txt ionization.txt; do "$CMP" iser/$f ip1/$f 0 0; done
run 3 short.deck $IT output.dir=imp > imp.log
for f in axis_00020.txt map_00020.txt bunches.txt ionization.txt; do "$CMP" iser/$f imp/$f 1e-6 1e-9; done
if [ -n "$DEV" ]; then
  GEMPIC_PIPELINE_ENGINE=1 OMP_NUM_THREADS=2 runx 3 "$DEV" short.deck $IT $DB output.dir=idv > idv.log
  for f in axis_00020.txt map_00020.txt bunches.txt ionization.txt; do "$CMP" iser/$f idv/$f 1e-6 1e-9; done
fi
echo "  ionization electrons from a short source (trap_gamma_ion, ionized_source_weight): 1 rank pipelined, 3 ranks = serial$([ -n "$DEV" ] && echo ", also on the device")"
# heavy bunch particles and their decay: muons and pions in a linear wake (beam pushes continued across the ranks:
# the muons fall back through the blocks), decay as weight loss with the mean-field push, restart
MU="numerics.backend=serial"
"$EXE" "$SRC/tests/muon_wake.deck" $MU output.dir=mser > mser.log
GEMPIC_PIPELINE=1 "$EXE" "$SRC/tests/muon_wake.deck" $MU output.dir=mp1 > mp1.log
for f in axis_00017.txt bunches.txt; do "$CMP" mser/$f mp1/$f 0 0; done
run 3 "$SRC/tests/muon_wake.deck" $MU output.dir=mmp > mmp.log
for f in axis_00017.txt bunches.txt; do "$CMP" mser/$f mmp/$f 1e-6 1e-9; done
MD="numerics.backend=serial numerics.beam_field=mean"
"$EXE" "$SRC/tests/muon_decay.deck" $MD output.dir=dser > dser.log
run 4 "$SRC/tests/muon_decay.deck" $MD output.dir=dmp > dmp.log
"$CMP" dser/bunches.txt dmp/bunches.txt 1e-6 1e-9
run 3 "$SRC/tests/muon_decay.deck" $MD output.dir=dck grid.z_end=0.5m output.checkpoint_every=25 > dck1.log
run 2 "$SRC/tests/muon_decay.deck" $MD output.dir=dck output.checkpoint_every=25 --restart latest > dck2.log
"$CMP" dser/bunches.txt dck/bunches.txt 1e-6 1e-9
if [ -n "$DEV" ]; then
  GEMPIC_PIPELINE_ENGINE=1 OMP_NUM_THREADS=2 runx 3 "$DEV" "$SRC/tests/muon_wake.deck" $DB output.dir=mdv > mdv.log
  for f in axis_00017.txt bunches.txt; do "$CMP" mser/$f mdv/$f 1e-6 1e-9; done
  GEMPIC_PIPELINE_ENGINE=1 OMP_NUM_THREADS=2 runx 3 "$DEV" "$SRC/tests/muon_decay.deck" $DB numerics.beam_field=mean \
    output.dir=ddv > ddv.log
  "$CMP" dser/bunches.txt ddv/bunches.txt 1e-6 1e-9
fi
# pi -> mu nu with the muon followed (decay times and angles carried by the particles): level and mean-field push,
# restart, device
PD="numerics.backend=serial output.particles=false"
"$EXE" "$SRC/tests/pion_decay.deck" $PD output.dir=pser > pser.log
GEMPIC_PIPELINE=1 "$EXE" "$SRC/tests/pion_decay.deck" $PD output.dir=pp1 > pp1.log
"$CMP" pser/bunches.txt pp1/bunches.txt 0 0
run 3 "$SRC/tests/pion_decay.deck" $PD output.dir=pmp > pmp.log
"$CMP" pser/bunches.txt pmp/bunches.txt 1e-9 1e-12
"$EXE" "$SRC/tests/pion_decay.deck" $PD numerics.beam_field=mean output.dir=pmser > pmser.log
run 4 "$SRC/tests/pion_decay.deck" $PD numerics.beam_field=mean output.dir=pmmp > pmmp.log
"$CMP" pmser/bunches.txt pmmp/bunches.txt 1e-9 1e-12
run 3 "$SRC/tests/pion_decay.deck" $PD output.dir=pck grid.z_end=2.5cm output.checkpoint_every=25 > pck1.log
run 2 "$SRC/tests/pion_decay.deck" $PD output.dir=pck output.checkpoint_every=25 --restart latest > pck2.log
"$CMP" pser/bunches.txt pck/bunches.txt 1e-9 1e-12
if [ -n "$DEV" ]; then
  GEMPIC_PIPELINE_ENGINE=1 OMP_NUM_THREADS=2 runx 3 "$DEV" "$SRC/tests/pion_decay.deck" $DB output.particles=false \
    output.dir=pdv > pdv.log
  "$CMP" pser/bunches.txt pdv/bunches.txt 1e-9 1e-12
fi
# mu -> e nu nu and the chain pi -> mu -> e; electrons slower than vz_min return to the streaming particles
"$EXE" "$SRC/tests/muon_products.deck" $PD output.dir=eser > eser.log
run 3 "$SRC/tests/muon_products.deck" $PD output.dir=emp > emp.log
"$CMP" eser/bunches.txt emp/bunches.txt 1e-9 1e-12
[ "$(grep -o 'to streaming: [0-9]*' eser.log)" = "$(grep -o 'to streaming: [0-9]*' emp.log)" ]
run 4 "$SRC/tests/muon_products.deck" $PD numerics.beam_field=mean output.dir=emm > emm.log
"$EXE" "$SRC/tests/muon_products.deck" $PD numerics.beam_field=mean output.dir=ems > ems.log
"$CMP" ems/bunches.txt emm/bunches.txt 1e-9 1e-12
echo "  muon decay into electrons, chain pi -> mu -> e: 3 ranks, mean-field push on 4 ranks = serial"
echo "  pion decay into muons: 1 rank pipelined, 3 ranks, mean-field push on 4 ranks, 3 -> 2 rank restart = serial$([ -n "$DEV" ] && echo ", also on the device")"
echo "  muons and pions (wake orbits, decay with the mean-field push): 1 rank pipelined, 3 and 4 ranks, 3 -> 2 rank restart = serial$([ -n "$DEV" ] && echo ", also on the device")"
rc=0
run 3 "$DECK" $C output.dir=w output.walltime_hours=1e-5 > w1.log || rc=$?
if [ $rc -ne 3 ]; then echo "expected exit code 3 at the wall-time limit, got $rc"; exit 1; fi
run 3 "$DECK" $C output.dir=w --restart latest > w2.log
compare w 1e-6 1e-9
if python3 -c "import numpy, h5py" 2>/dev/null; then
  python3 "$SRC/tests/lasy_files.py"
  sed -e 's|^flying_focus.*|laser { file = ffm.h5; zeta_center = 90 um; inject = boundary }|' \
    "$SRC/benchmarks/flying_focus/vacuum.deck" > ffl.deck
  L="grid.z_end=50um grid.absorber_strength=1 output.every=0 output.maps=false numerics.backend=serial output.lasy=true"
  "$EXE" ffl.deck $L output.dir=lser > lser.log
  run 3 ffl.deck $L output.dir=lmp > lmp.log
  "$CMP" lser/axis_00005.txt lmp/axis_00005.txt 1e-6 1e-9
  python3 -c "
import h5py, numpy as np
a, b = (h5py.File(d + '/lasy/laser_00005.h5')['/data/5/meshes/laserEnvelope'][()] for d in ('lser', 'lmp'))
assert np.abs(a - b).max() <= 1e-6 * np.abs(a).max()"
  echo "  LASY boundary injection and export: 3 ranks = serial"
fi
cd - > /dev/null
rm -rf "$WORK"
echo "mpi test passed"
