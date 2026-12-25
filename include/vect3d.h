#ifndef ACTN4_VECT3D_H
#define ACTN4_VECT3D_H

#include <math.h>

typedef struct {
    double x;
    double y;
    double z;
} dblv3d;

typedef struct {
    int x;
    int y;
    int z;
} intv3d;

typedef struct {
    double xx, xy, xz;
    double yx, yy, yz;
    double zx, zy, zz;
} tensor33;

#define DBLV3D_ZERO   ((dblv3d){0.0, 0.0, 0.0})
#define INTV3D_ZERO   ((intv3d){0, 0, 0})
#define TENSOR33_ZERO ((tensor33){0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0})

static inline dblv3d vzero(void) {
    return DBLV3D_ZERO;
}

static inline dblv3d vsum(dblv3d a, dblv3d b) {
    return (dblv3d){a.x + b.x, a.y + b.y, a.z + b.z};
}

static inline dblv3d vdif(dblv3d a, dblv3d b) {
    return (dblv3d){a.x - b.x, a.y - b.y, a.z - b.z};
}

static inline dblv3d vscale(double s, dblv3d a) {
    return (dblv3d){a.x * s, a.y * s, a.z * s};
}

static inline dblv3d vdiv(double s, dblv3d a) {
    double inv = 1.0 / s;
    return (dblv3d){a.x * inv, a.y * inv, a.z * inv};
}

static inline double vdot(dblv3d a, dblv3d b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

static inline double vnorm2(dblv3d a) {
    return a.x * a.x + a.y * a.y + a.z * a.z;
}

static inline double vnorm(dblv3d a) {
    return sqrt(vnorm2(a));
}

static inline dblv3d vunit(dblv3d a) {
    double n = vnorm(a);
    if (n == 0.0) return DBLV3D_ZERO;
    return vdiv(n, a);
}

static inline double cos_angle(dblv3d a, dblv3d b) {
    double na = vnorm(a);
    double nb = vnorm(b);
    if (na == 0.0 || nb == 0.0) return 1.0;
    return vdot(a, b) / (na * nb);
}

static inline int intv3d_equal(intv3d a, intv3d b) {
    return (a.x == b.x && a.y == b.y && a.z == b.z);
}

static inline dblv3d intv3d_to_dblv3d(intv3d a) {
    return (dblv3d){(double)a.x, (double)a.y, (double)a.z};
}

static inline tensor33 tensor33_add(tensor33 a, tensor33 b) {
    return (tensor33){
        a.xx + b.xx, a.xy + b.xy, a.xz + b.xz,
        a.yx + b.yx, a.yy + b.yy, a.yz + b.yz,
        a.zx + b.zx, a.zy + b.zy, a.zz + b.zz
    };
}

static inline tensor33 tensor33_dif(tensor33 a, tensor33 b) {
    return (tensor33){
        a.xx - b.xx, a.xy - b.xy, a.xz - b.xz,
        a.yx - b.yx, a.yy - b.yy, a.yz - b.yz,
        a.zx - b.zx, a.zy - b.zy, a.zz - b.zz
    };
}

static inline tensor33 tensor33_scale(double s, tensor33 a) {
    return (tensor33){
        a.xx * s, a.xy * s, a.xz * s,
        a.yx * s, a.yy * s, a.yz * s,
        a.zx * s, a.zy * s, a.zz * s
    };
}

static inline tensor33 tensor33_outer(dblv3d a, dblv3d b) {
    return (tensor33){
        a.x * b.x, a.x * b.y, a.x * b.z,
        a.y * b.x, a.y * b.y, a.y * b.z,
        a.z * b.x, a.z * b.y, a.z * b.z
    };
}

static inline double tensor33_trace(tensor33 a) {
    return a.xx + a.yy + a.zz;
}

static inline dblv3d tensor33_vect3(tensor33 a, dblv3d v) {
    return (dblv3d){
        a.xx * v.x + a.xy * v.y + a.xz * v.z,
        a.yx * v.x + a.yy * v.y + a.yz * v.z,
        a.zx * v.x + a.zy * v.y + a.zz * v.z
    };
}

#endif /* ACTN4_VECT3D_H */
