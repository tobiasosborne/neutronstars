#!/bin/bash
# usage: W=/path/to/mutated/copy mutants.sh "mutant numbers" "test binaries"; export W
cd "$W"; export RAYON_NUM_THREADS=1; O=$W/mutlog; mkdir -p $O
one(){ n=$1; b=$2; c=ns-render; case $b in session|surface|hero) c=flyby;; esac
 T=$(ls -t target/release/deps/$b-* | grep -v '\.d$' | head -1); f=$O/$b.$n.txt
 ( cd crates/$c; AUDIT_MUT=$n timeout 900 nice $W/$T --nocapture --test-threads 1 > $f 2>&1 )
 r=$(grep -h "test result" $f | cut -c1-60); fails=$(sed -n '/^failures:$/,$p' $f | grep '^    ' | sort -u | tr -d ' ' | tr '\n' ' ')
 echo "$n $b | ${r:-NO RESULT (timeout or abort)} | $fails" >> $O/summary.txt; }
export -f one; export O
for b in $2; do for n in $1; do echo $n $b; done; done | xargs -P 2 -L 1 bash -c 'one $0 $1'
