package hype.extended.utility;

import processing.core.PVector;

/**
 * Curl of a periodic tensor-product Catmull-Rom vector potential.
 * The potential and its first derivatives agree across cell faces. Inside
 * each cell, mixed partials cancel in div(curl(A)). No finite differences
 * or temporary vectors are needed at sample time.
 */
final class HCurlSampler {
	private HCurlSampler() {}

	// For index i, use the four coefficients of the cubic and its derivative.
	private static float weight(int i, float t) {
		switch(i) {
		case 0: return -0.5f*t*(1-t)*(1-t);
		case 1: return 1 + t*t*(1.5f*t-2.5f);
		case 2: return t*(0.5f + t*(2-1.5f*t));
		default: return 0.5f*t*t*(t-1);
		}
	}

	private static float derivative(int i, float t) {
		switch(i) {
		case 0: return -0.5f + t*(2-1.5f*t);
		case 1: return t*(4.5f*t-5);
		case 2: return 0.5f + t*(4-4.5f*t);
		default: return t*(1.5f*t-1);
		}
	}

	/** Coordinates must be wrapped into [0, size) before entering the stencil. */
	static PVector sample(float[] a, int nx, int ny, int nz,
			float x, float y, float z, PVector out) {
		int ix = (int)x, iy = (int)y, iz = (int)z;
		float u = x-ix, v = y-iy, w = z-iz;
		int x0 = 3*(ix == 0 ? nx-1 : ix-1);
		int x1 = 3*ix;
		int x2 = ix+1 == nx ? 0 : x1+3;
		int x3 = x2+3 == 3*nx ? 0 : x2+3;
		float a0 = weight(0,u), a1 = weight(1,u), a2 = weight(2,u), a3 = weight(3,u);
		float d0 = derivative(0,u), d1 = derivative(1,u), d2 = derivative(2,u), d3 = derivative(3,u);
		float vx = 0, vy = 0, vz = 0;
		int layer = iz == 0 ? nz-1 : iz-1;
		for(int k=0; k<4; k++) {
			float wz = weight(k,w), dz = derivative(k,w);
			int row = iy == 0 ? ny-1 : iy-1;
			for(int j=0; j<4; j++) {
				float wy = weight(j,v), dy = derivative(j,v);
				int base = 3*nx*(layer*ny + row);
				int l = base+x0, m = base+x1, n = base+x2, r = base+x3;
				// Contract one row along x. Only Ay and Az need x derivatives.
				float ax = a0*a[l] + a1*a[m] + a2*a[n] + a3*a[r];
				float ay = a0*a[l+1] + a1*a[m+1] + a2*a[n+1] + a3*a[r+1];
				float az = a0*a[l+2] + a1*a[m+2] + a2*a[n+2] + a3*a[r+2];
				float dxY = d0*a[l+1] + d1*a[m+1] + d2*a[n+1] + d3*a[r+1];
				float dxZ = d0*a[l+2] + d1*a[m+2] + d2*a[n+2] + d3*a[r+2];
				vx += dy*wz*az - wy*dz*ay;
				vy += wy*dz*ax - wy*wz*dxZ;
				vz += wy*wz*dxY - dy*wz*ax;
				if(++row == ny) row = 0;
			}
			if(++layer == nz) layer = 0;
		}
		return out.set(vx,vy,vz);
	}
}
