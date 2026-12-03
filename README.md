# EKF Tool for Differential Mobile Robots

A small, easy-to-use **Extended Kalman Filter (EKF)** for a two-wheel
differential-drive robot. It fuses an **IMU** (accelerometer + gyroscope) with
**wheel encoders** to estimate the robot's planar motion state and sensor biases.

The goal of the project is to give the robotics community a compact, readable
EKF that is simple to drop into a control loop and simple to tune.

---

## Table of Contents

- [Motivation](#motivation)
- [Overview](#overview)
- [Features](#features)
- [State Vector](#state-vector)
- [Filter Model](#filter-model)
  - [Prediction Step](#prediction-step-imu)
  - [Update Step](#update-step-encoders)
  - [Outlier Rejection](#outlier-rejection)
- [Project Structure](#project-structure)
- [Requirements](#requirements)
- [Building](#building)
- [Quick Start](#quick-start)
- [Noise Tuning](#noise-tuning)
  - [Process Noise Q (IMU)](#process-noise-q-imu)
  - [Measurement Noise R (Encoders)](#measurement-noise-r-encoders)
  - [Initial Covariance P0](#initial-covariance-p0)
- [API Reference](#api-reference)
- [Example Integration Loop](#example-integration-loop)
- [Units and Conventions](#units-and-conventions)
- [Design Notes and Limitations](#design-notes-and-limitations)
- [License](#license)

---

## Motivation

Most robotics hobbyists come from a **mechanical or electronics background**.
They can design the chassis, wire the sensors, and get the motors spinning — but
when it comes to the **Extended Kalman Filter**, many only know it as "the filter
that removes noise." They often do not know how to implement it from scratch or
how to tune it for their own robot.

This project was built to close that gap. It provides a small, readable, and
well-documented EKF for the most common hobby-robot setup — a two-wheel
differential-drive platform with an IMU and wheel encoders. The code stays
intentionally simple, the tuning workflow is scripted (`tunning.py`), and every
matrix (`A`, `B`, `C`, `Q`, `R`, `P`, `G`) is exposed so that a hobbyist can see
what is happening and learn by doing.

---

## Overview

The filter models a planar differential-drive robot:

- **IMU** accelerometer and gyroscope drive the `predict()` step.
- **Left/right wheel encoders** drive the `update()` step.
- The filter estimates **heading, world-frame velocity, body yaw rate, and
  sensor biases** (accelerometer X/Y bias and gyroscope Z bias).

> Note: the state does **not** include world-frame position `(x, y)`. The filter
> estimates velocity and heading; position must be integrated separately by the
> user if needed.

---

## Features

- Predict/update EKF with analytic Jacobians.
- Accelerometer and gyroscope **bias estimation** (including bias random walk).
- **Mahalanobis-distance gating** to reject encoder outliers.
- Numerically stable **Joseph-form** covariance update and covariance
  symmetrization.
- Python **Allan-deviation tuning tool** to estimate IMU noise (`Q`) from a log.
- Header-only Eigen dependency bundled in `library/eigen` — no external install.

---

## State Vector

The state is a 7×1 vector:

```text
X = [ theta, vx, vy, wz, bias_ax, bias_ay, bias_wz ]^T
```

| Index | Symbol     | Meaning                              | Unit    | Frame |
|-------|------------|--------------------------------------|---------|-------|
| 0     | `theta`    | Heading angle                        | rad     | world |
| 1     | `vx`       | Linear velocity X                    | m/s     | world |
| 2     | `vy`       | Linear velocity Y                    | m/s     | world |
| 3     | `wz`       | Yaw rate                             | rad/s   | body  |
| 4     | `bias_ax`  | Accelerometer X bias                 | m/s²    | —     |
| 5     | `bias_ay`  | Accelerometer Y bias                 | m/s²    | —     |
| 6     | `bias_wz`  | Gyroscope Z bias                     | rad/s   | —     |

Internally the class exposes the full matrices (`X`, `P`, `A`, `B`, `Q`, `C`,
`R`, `S`, `G`) so they can be inspected or overridden if needed.

---

## Filter Model

### Prediction step (IMU)

Inputs: `ax`, `ay` (body-frame acceleration, m/s²), `wz` (body-frame yaw rate,
rad/s), and `dt` (time since last call, s). With `gx = ax - bias_ax` and
`gy = ay - bias_ay`:

```text
theta   <- theta   + dt * (wz - bias_wz)
vx      <- vx      + dt * ( cos(theta)*gx - sin(theta)*gy )
vy      <- vy      + dt * ( sin(theta)*gx + cos(theta)*gy )
wz      <- wz - bias_wz
bias_ax <- bias_ax
bias_ay <- bias_ay
bias_wz <- bias_wz
```

The state-transition Jacobian `A` is:

```text
A = I
A(0,3) = dt
A(1,0) = -dt * ( sin(theta)*gx + cos(theta)*gy )
A(1,4) = -dt*cos(theta)     A(1,5) =  dt*sin(theta)
A(2,0) =  dt * ( cos(theta)*gx - sin(theta)*gy )
A(2,4) = -dt*sin(theta)     A(2,5) = -dt*cos(theta)
A(3,3) = 0                  A(3,6) = -1
```

The noise Jacobian `G` (7×6) maps process noise on `ax`, `ay`, `wz` and the
three biases into the state. The covariance prediction is:

```text
P <- A * P * A^T + G * Q * G^T * dt
P <- 0.5 * (P + P^T)        // keep symmetric
```

### Update step (encoders)

Inputs: `v_right`, `v_left` (wheel **linear** speeds, m/s).

The forward velocity in the world frame projected onto the body forward axis is:

```text
vk = vx*cos(theta) + vy*sin(theta)
```

The differential-drive measurement model for each wheel is:

```text
h_right = vk + wz * L / 2
h_left  = vk - wz * L / 2
```

where `L` is the distance between the wheels (m), set with
`set_distance_between_wheels()`.

Innovation and Jacobian `C` (2×7):

```text
y = [ v_right - h_right , v_left - h_left ]^T

C(0,0) = C(1,0) = -sin(theta)*vx + cos(theta)*vy
C(0,1) = C(1,1) =  cos(theta)
C(0,2) = C(1,2) =  sin(theta)
C(0,3) =  L/2      C(1,3) = -L/2
```

Innovation covariance and Kalman gain:

```text
S = C * P * C^T + R
K = P * C^T * S^-1
```

State and covariance update (Joseph form for numerical stability):

```text
X <- X + K * y
P <- (I - K*C) * P * (I - K*C)^T + K * R * K^T
P <- 0.5 * (P + P^T)
```

### Outlier rejection

Before applying the correction, the filter computes the squared Mahalanobis
distance of the innovation:

```text
d² = y^T * S^-1 * y
```

If `d² > 9.2` the measurement is treated as an outlier, the update is skipped
(`X` and `P` unchanged), and `reject_measurement` is set to `true`. The
threshold `9.2` corresponds approximately to the 99% quantile of a chi-square
distribution with 2 degrees of freedom. Otherwise `reject_measurement` is
`false`.

---

## Project Structure

```text
ekf_project/
├── include/
│   └── ekf.hpp          # Class declaration (state and matrix types)
├── src/
│   └── ekf.cpp          # Predict / update / setters implementation
├── tunning.py           # IMU noise tuning (Allan deviation) -> Q values
├── requirement.txt      # Python dependencies for tunning.py
├── library/
│   └── eigen/           # Bundled Eigen linear algebra library
├── guide.txt            # Original plain-text usage guide
└── README.md            # This document
```

---

## Requirements

**C++**

- A C++17-capable compiler (e.g. `g++`).
- Eigen — already bundled under `library/eigen` (no separate install needed).

**Python (only for `tunning.py`)**

```bash
pip install -r requirement.txt
```

which installs:

- `numpy`
- `allantools`

---

## Building

There is no CMake file; compile directly. For example, with a `main.cpp`:

```bash
g++ -std=c++17 -O2 -I include -I library/eigen main.cpp src/ekf.cpp -o ekf_demo
./ekf_demo
```

---

## Quick Start

```cpp
#include "ekf.hpp"

int main() {
    ekf f;

    // 1) Geometry
    f.set_distance_between_wheels(0.30);   // L in meters

    // 2) Initial state
    f.set_initial_state(/*theta*/ 0.0, /*vx*/ 0.0, /*vy*/ 0.0, /*wz*/ 0.0,
                        /*bias_ax*/ 0.0, /*bias_ay*/ 0.0, /*bias_wz*/ 0.0);

    // 3) Noise (Q values from tunning.py, R set by hand — see below)
    f.set_Q(q1, q2, q3, q4, q5, q6);
    f.set_R(r_right, r_left);

    // 4) In your control loop, every dt seconds
    f.predict(ax, ay, wz, dt);        // IMU
    f.update(v_right, v_left);        // encoders (linear speeds)

    if (f.reject_measurement) {
        // encoder reading was rejected as an outlier
    }

    double theta = f.X(0);
    double vx    = f.X(1);            // world frame
    double vy    = f.X(2);            // world frame
    double wz_e  = f.X(3);
}
```

---

## Noise Tuning

Two covariance matrices matter:

| Matrix | Source of noise        | How to obtain                       |
|--------|------------------------|-------------------------------------|
| `Q`    | IMU (accel + gyro)     | `tunning.py` (Allan deviation)      |
| `R`    | Wheel encoders         | You set it (variance of wheel speed)|

### Process Noise Q (IMU)

`tunning.py` estimates noise from a **stationary** IMU log using overlapping
Allan deviation (`allantools.oadev`):

- **White noise** (Allan slope ≈ −0.5) → white-noise coefficients `q1..q3`.
- **Rate random walk** (Allan slope ≈ +0.5) → bias-drift coefficients `q4..q6`.

```python
import numpy as np
from tunning import q_from_imu

# ax, ay: accelerometer samples [m/s^2]
# gz:     gyroscope Z samples  [rad/s]
# fs:     sampling rate        [Hz]

q1, q2, q3, q4, q5, q6 = q_from_imu(ax, ay, gz, fs)
```

Returned values:

| Value | Meaning                                        |
|-------|------------------------------------------------|
| `q1`  | Accelerometer X white-noise coefficient        |
| `q2`  | Accelerometer Y white-noise coefficient        |
| `q3`  | Gyroscope Z white-noise coefficient            |
| `q4`  | Accelerometer X random-walk (bias drift)       |
| `q5`  | Accelerometer Y random-walk (bias drift)       |
| `q6`  | Gyroscope Z random-walk (bias drift)           |

Pass them to the filter with `f.set_Q(q1, q2, q3, q4, q5, q6)`.

> `tunning.py` computes **only `Q`**. It does not compute `R`.

### Measurement Noise R (Encoders)

`R` is the 2×2 covariance of the wheel **linear speed** measurements:

```text
R = [ r_right   0     ]
    [   0     r_left  ]
```

```cpp
f.set_R(r_right, r_left);
```

Estimate it by logging each wheel's linear speed while stationary (or at
constant speed), then take the variance (standard deviation squared). Typical
values are small, roughly `1e-4` to `1e-2` (m/s)², depending on encoder
resolution, wheel radius, and floor grip.

- Small `R` → trust encoders more.
- Large `R` → trust encoders less (rely more on IMU).

### Initial Covariance P0

The constructor initializes `P` to the identity. For a meaningful start, set
`P0` from the expected worst-case range of each state at startup:

```text
range = x0max - x0min
P0    = (x0max - x0min) * (x0max - x0min)^T / 2
```

```cpp
Eigen::Matrix<double,7,1> x0min, x0max;
Eigen::Matrix<double,7,1> d = x0max - x0min;
f.P = d * d.transpose() / 2.0;
```

Suggested ranges (adjust to your robot):

| State     | Typical range          | Example     |
|-----------|------------------------|-------------|
| `theta`   | ±π, or ±0.1 if known   | `-0.1 .. 0.1` |
| `vx`      | ±v_max                 | `-1e-3 .. 1e-3` at rest |
| `vy`      | ±v_max                 | `-1e-3 .. 1e-3` at rest |
| `wz`      | ±w_max                 | `-2 .. 2`   |
| `bias_ax` | accel bias range       | `-0.5 .. 0.5` |
| `bias_ay` | accel bias range       | `-0.5 .. 0.5` |
| `bias_wz` | gyro bias range        | `-0.1 .. 0.1` |

Rules of thumb:

- If `x0max == x0min`, the variance is zero and the filter becomes
  overconfident — add a small value (e.g. `1e-6`).
- Larger range → larger `P0` → the filter trusts the initial guess less.
- `P0` matters mainly at startup; it converges after a few updates.

---

## API Reference

The `ekf` class is declared in `include/ekf.hpp`.

| Method | Description |
|--------|-------------|
| `ekf()` | Constructs the filter. `X=0`, `P=I`, `A=I`, `Q=I`, `R=I`. |
| `void predict(double ax, double ay, double wz, double dt)` | IMU prediction step. Body-frame accel (m/s²), body yaw rate (rad/s), time step (s). |
| `void update(double v_right, double v_left)` | Encoder correction step with wheel linear speeds (m/s). |
| `void set_initial_state(theta, vx, vy, wz, bias_ax, bias_ay, bias_wz)` | Set the full initial state vector. |
| `void set_bias(double bias_ax, double bias_ay, double bias_wz)` | Set only the three bias states. |
| `void set_Q(q1, q2, q3, q4, q5, q6)` | Fill the diagonal of the 6×6 process noise covariance. |
| `void set_R(double r1, double r2)` | Set the diagonal of the 2×2 encoder noise covariance. |
| `void set_distance_between_wheels(double L)` | Set wheel separation `L` (m). Required before `update()`. |
| `bool reject_measurement` | `true` if the last `update()` was rejected as an outlier. |

Public matrices available for inspection/override: `X`, `P`, `A`, `B`, `Q`,
`C`, `R`, `S`, `G`, and `I`.

---

## Example Integration Loop

```cpp
const double dt = 0.01;                  // 100 Hz
const double ticks_per_rev = 1024.0;
const double wheel_radius = 0.05;        // m
const double two_pi = 2.0 * M_PI;

while (running) {
    // --- read sensors ---
    double ax, ay, wz;                   // from IMU, body frame
    long dticks_r, dticks_l;             // encoder deltas

    double v_right = (dticks_r / ticks_per_rev) * (two_pi * wheel_radius) / dt;
    double v_left  = (dticks_l / ticks_per_rev) * (two_pi * wheel_radius) / dt;

    // --- filter ---
    f.predict(ax, ay, wz, dt);
    f.update(v_right, v_left);

    // --- consume estimate ---
    double theta = f.X(0);
    double vx    = f.X(1);
    double vy    = f.X(2);
}
```

Keep `dt` identical for the encoder speed computation and the filter calls, and
keep units consistent.

---

## Units and Conventions

- Angles in **radians**, distances in **meters**, time in **seconds**.
- `vx`, `vy`, and `theta` are in the **world** frame.
- `ax`, `ay`, and `wz` inputs are in the **body** frame.
- `v_right` / `v_left` are **linear wheel speeds** (m/s), not raw encoder ticks.
- Positive `wz` is a counter-clockwise yaw (standard right-hand convention).

---

## Design Notes and Limitations

- **No position states.** `(x, y)` are not estimated; integrate world velocity
  externally if you need position.
- **Planar, 2D motion only.** Roll/pitch and vertical dynamics are not modeled.
- **Lateral velocity is not directly measured.** Encoders only constrain forward
  velocity and the differential yaw contribution; `vy` relies on the IMU model.
- **Bias observability depends on motion/excitation.** Bias states converge best
  when the robot actually moves.
- **Outlier threshold is fixed at 9.2** (≈ 99% for 2 DOF). Adjust in
  `src/ekf.cpp` if your encoder statistics differ.
- **`Q` scaling uses `dt`, `P0` is user-set**, and no CMake/install target is
  provided — integrate the two source files into your own build.

---

## License

No license file is included in this repository. Add one (e.g. MIT) before
distributing or reusing publicly.
