# Verification

From the manuscript directory, run the following with a C++17 compiler, Node.js, and Python 3:

```sh
mkdir -p replay
gzip -cd verification/certificate.tree.gz > replay/certificate.tree
c++ -O3 -std=c++17 verification/verify_a3.cpp -o replay/verify-a3
replay/verify-a3 replay/certificate.tree
node verification/verify_a4.js 1000000000000000000 \
  -997770627158780027 -935151215316208929 -806451271659005318 \
  -585170966703545197 -230031490560689346 70085853695834741 \
  322130391939240461 546908679696634833 782611632165885419
(cd verification && python3 check_local_new.py)
node verification/a4_phase_active.js
node verification/a4_phase_prefix.js
node verification/a4_phase_obstruction.js
node verification/a4_middle.js
node verification/a4_ordinary.js
node verification/a4_entrance.js
node verification/a4_optimized_fallback.js
node verification/critical_34_small.js
node verification/verify_a5_joint.js
node verification/verify_a5_branches.js
node verification/verify_a5_saturation.js
```

The compressed order-three certificate is checked by the C++ verifier. The order-four and order-five scripts replay finite parts of the bounds and structural classifications. The [order-five lower-bound supplement](../companion/five-lower/order-five-lower-bound.pdf) has its own [verification instructions](../companion/five-lower/README.md). For the analytic case arguments see the [companion volume](../companion/proof-volume.pdf) and the [critical-layer notes](../companion/critical-layers.pdf).
