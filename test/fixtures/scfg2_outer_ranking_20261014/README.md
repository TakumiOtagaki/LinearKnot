# Outer ranking integration witness

`bpRNA_RFAM_27342.txt` is the 132-nt given-scaffold input already used in the
2026-10-14 pilot-exponent and constant-factor studies. It is frozen here so
API/CLI tests do not depend on ignored benchmark artifacts.

At baseline `9c76f292`, Turner04 / dangles=2 / RequireWeakClosure / beam20:
ordinary ranking gives log Z=56.550132046364084; outer with q=2/3, p=8 and
frontier4p gives log Z=60.715913323849691. These are ranking-regression values,
not an independent semantic oracle. Patched legacy inside remains primary.

On the v0.2.3 model with the same settings, the baseline gives log Z
56.550132047788956 and the bounded-max guide gave 60.715913333152933.
Replacing the guide with the retained pilot outside gives 56.550132047991717.
The exact calculation (without beam-only limits) gives 60.745993996924241.
