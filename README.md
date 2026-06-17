# Two Masses over a Frictionless Corner

*Group 4 - hojungod: 김호준, 홍진우, 최부겸*

Physics simulation based on:
> C. Rasinariu and A. Gangopadhyaya, *"The motion of two identical masses connected by an ideal string symmetrically placed over a corner,"* Am. J. Phys. **84**, 836–840 (2016). https://doi.org/10.1119/1.4962226

---

## Overview

Two identical masses (m each) are connected by an ideal string of length L and placed symmetrically over a frictionless V-shaped corner with opening angle α. The string midpoint P lies on the corner's angle bisector at distance w from the apex O.

Despite both masses descending under gravity, the midpoint P moves **toward** the corner O — a counterintuitive result that follows from Newton's second law applied to the geometry of the constrained string.

### Key theoretical results

| Quantity | Formula |
|---|---|
| Hanging angle from vertical | β = α / 2 |
| Constant acceleration of P toward O | \|ẅ\| = g · sin(α/2) |
| Speed of each mass | v = \|ẇ\|  (same speed as P) |
| Max table tilt for string to ascend | θ_max = arcsin(tan(α/2)) |

---

## Project structure

```
PhysicsProjectGroup4/
├── physics.py      # CornerSystem class — geometry and kinematics
├── main.py         # Entry point: 3-D animation + graphs + CLI
└── README.md
```

---

## Setup

Requires **Python 3.12** and the packages listed below.

```bash
python3 -m venv venv
source venv/bin/activate          # Windows: venv\Scripts\activate
pip install numpy matplotlib scipy
```

---

## Usage

```bash
source venv/bin/activate
python main.py [options]
```

### Options

| Flag | Default | Description |
|---|---|---|
| `--alpha` | 90 | Corner angle α in degrees |
| `--length` | 1.0 | String length L in metres |
| `--mass` | 0.1 | Mass of each block in kg |
| `--w0` | L/3 | Initial position of P from corner in m |

### Examples

```bash
# Default: α = 90°, L = 1 m, m = 100 g
python main.py

# Right-angle corner with lighter masses
python main.py --alpha 90 --length 1.0 --mass 0.05

# Narrow corner
python main.py --alpha 60 --length 0.8 --mass 0.1

# Wide corner, custom initial position
python main.py --alpha 120 --length 1.2 --mass 0.2 --w0 0.3
```

---

## Output

### Console

Prints key theoretical values on startup:

```
====================================================
  Two Masses over a Frictionless Corner
  Rasinariu & Gangopadhyaya, Am. J. Phys. 84 (2016)
====================================================
  Corner angle        α  = 90.0°
  String length       L  = 1.000 m
  Mass (each)         m  = 100.0 g
  Initial P position  w₀ = 0.333 m

  Theoretical Results
  ------------------------------------------------
  Hanging angle       β  = α/2 = 45.00°
  P acceleration     |ẅ| = g·sin(β) = 6.9367 m/s²
  Max tilt angle  θ_max  = 90.00°
  Simulation duration    = 0.3100 s
  Initial hang length h₀ = 0.264 m
  Final  hang length  h  = 0.500 m
====================================================
```

### Figure 1 — 3-D animation

Interactive animation showing:
- The V-shaped corner arms on the table (z = 0 plane)
- The full string path: Mass A → contact point Q_A → midpoint P → Q_B → Mass B
- Coloured trajectory trails for each mass
- Live readout of time, w, speed, and hanging length

The animation plays in ~10× slow motion and loops continuously.

### Figure 2 — Simulation graphs (2 × 3 layout)

| Position | Content |
|---|---|
| Top-left | Position of P, w(t) — parabolic decay |
| Top-centre | Speed of P, \|ẇ(t)\| — linear increase |
| Top-right | Height of masses z(t) — monotone descent |
| Bottom-left | Energy vs time: total KE, PE released, and sum (conservation check) |
| Bottom-centre | Theoretical \|ẅ\| = g·sin(α/2) vs corner angle α |
| Bottom-right | Maximum tilt angle θ_max vs corner angle α |

---

## Physical setup (coordinate system)

```
             +y (bisector)
              |
   Arm A  \   |   / Arm B
  (-sb,cb,0)\ | /(+sb,cb,0)
              O  (apex, origin)

   Table surface: z = 0
   Gravity:       -z direction
   β = α/2,  sb = sin β,  cb = cos β
```

Contact point on Arm A: Q_A = w·cos β · (−sin β, cos β, 0)

Hanging direction for Mass A: (−sin β cos β, −sin²β, −cos β)

Mass positions are fully determined by the scalar coordinate w(t).

---

## References

1. C. Rasinariu and A. Gangopadhyaya, Am. J. Phys. **84**, 836 (2016)
2. A. A. Gallitto and E. Fiordilino, Phys. Educ. **46**, 682 (2011)
3. S. C. Gandhi and C. J. Efthimiou, Eur. J. Phys. **26**, 681 (2005)
