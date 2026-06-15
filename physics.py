import numpy as np


class CornerSystem:
    """
    Two identical masses connected by an ideal string of length L placed
    symmetrically over a frictionless V-shaped corner of half-angle beta = alpha/2.

    Coordinate system
    -----------------
    - Corner O at origin
    - Bisector of corner angle along +y axis  (P travels along +y)
    - Table surface at z = 0
    - Gravity along -z
    - Arm A extends toward (-sin β,  cos β, 0)  [upper-left]
    - Arm B extends toward (+sin β,  cos β, 0)  [upper-right]

    Key results (Rasinariu & Gangopadhyaya, 2016)
    ---------------------------------------------
    beta      = alpha / 2
    w''       = -g sin(beta)          [constant acceleration of midpoint P]
    v_mass    = |w'|                  [each mass moves at speed |w'|]
    theta_max = arcsin(tan(beta))     [max tilt angle on inclined table]
    """

    def __init__(self, alpha_deg, string_length, mass, g=9.81, w0=None, wdot0=0.0):
        self.alpha = np.radians(alpha_deg)
        self.L = string_length
        self.m = mass
        self.g = g
        self.beta = self.alpha / 2
        self.sb = np.sin(self.beta)
        self.cb = np.cos(self.beta)
        self.accel = -g * self.sb

        max_w = self.L / (2 * self.sb) if self.sb > 1e-9 else np.inf
        default_w0 = min(self.L / 3, max_w * 0.8)
        self.w0 = w0 if w0 is not None else default_w0
        if self.w0 >= max_w:
            self.w0 = max_w * 0.8

        self.wdot0 = wdot0

    # ------------------------------------------------------------------
    # Kinematics of the string midpoint P
    # ------------------------------------------------------------------

    def w(self, t):
        return self.w0 + self.wdot0 * t + 0.5 * self.accel * t ** 2

    def wdot(self, t):
        return self.wdot0 + self.accel * t

    def t_final(self):
        a, b, c = 0.5 * self.accel, self.wdot0, self.w0
        disc = b ** 2 - 4 * a * c
        if disc < 0:
            return 5.0
        sq = np.sqrt(max(disc, 0.0))
        roots = [(-b + sq) / (2 * a), (-b - sq) / (2 * a)]
        valid = [r for r in roots if r > 1e-9]
        return min(valid) if valid else 5.0

    # ------------------------------------------------------------------
    # Geometry at time t
    # ------------------------------------------------------------------

    def geometry(self, t):
        """
        Returns (P, Q_A, Q_B, mass_A, mass_B, w_t, h_t) as numpy arrays.

        P       : midpoint of string on bisector
        Q_A/Q_B : contact points where string bends over each arm
        mass_A/B: 3-D positions of the masses
        w_t     : distance OP
        h_t     : hanging length on each side
        """
        w_t = self.w(t)
        h_t = self.L / 2 - w_t * self.sb
        sb, cb = self.sb, self.cb

        P = np.array([0.0, w_t, 0.0])

        s = w_t * cb
        Q_A = np.array([-s * sb, s * cb, 0.0])
        Q_B = np.array([s * sb, s * cb, 0.0])

        hang_A = np.array([-sb * cb, -(sb ** 2), -cb])
        hang_B = np.array([sb * cb, -(sb ** 2), -cb])

        mass_A = Q_A + h_t * hang_A
        mass_B = Q_B + h_t * hang_B

        return P, Q_A, Q_B, mass_A, mass_B, w_t, h_t

    def arm_tip(self, arm_length):
        sb, cb = self.sb, self.cb
        tip_A = np.array([-arm_length * sb, arm_length * cb, 0.0])
        tip_B = np.array([arm_length * sb, arm_length * cb, 0.0])
        return tip_A, tip_B

    # ------------------------------------------------------------------
    # Derived physical quantities
    # ------------------------------------------------------------------

    def theta_max_deg(self):
        t = np.tan(self.beta)
        if t >= 1.0:
            return 90.0
        return float(np.degrees(np.arcsin(t)))

    def kinetic_energy(self, t):
        v = self.wdot(t)
        return 2 * 0.5 * self.m * v ** 2

    def potential_energy(self, t):
        w_t = self.w(t)
        h_t = self.L / 2 - w_t * self.sb
        z_mass = -h_t * self.cb
        return 2 * self.m * self.g * z_mass

    def center_of_mass_z(self, t):
        _, _, _, mA, mB, _, _ = self.geometry(t)
        return (mA[2] + mB[2]) / 2

    # ------------------------------------------------------------------
    # Batch simulation
    # ------------------------------------------------------------------

    def simulate(self, n_points=400):
        tf = self.t_final()
        t_arr = np.linspace(0, tf * 0.97, n_points)
        geom = [self.geometry(t) for t in t_arr]
        return t_arr, geom
