package hype.extended.utility;

import processing.core.PVector;
import jdk.incubator.vector.FloatVector;
import jdk.incubator.vector.VectorMask;
import jdk.incubator.vector.VectorShuffle;
import jdk.incubator.vector.VectorSpecies;

/**
 * Optional Java 21 implementation for 512-bit SIMD. Use create() once
 * at setup. The usual HFlowField3D API, including curlFrame, is unchanged.
 */
public final class HVectorFlowField3D extends HFlowField3D {
	private static final VectorSpecies<Float> S = FloatVector.SPECIES_512;

	public static HFlowField3D create(int columns, int rows, int layers) {
		if(columns < 4 || rows < 4 || layers < 4 || FloatVector.SPECIES_PREFERRED.length() != S.length())
			return new HFlowField3D(columns, rows, layers);
		return new HVectorFlowField3D(columns, rows, layers);
	}

	private HVectorFlowField3D(int columns, int rows, int layers) {
		super(columns, rows, layers, Math.addExact(4, Math.multiplyExact(9, Math.multiplyExact(rows, layers))));
	}

	@Override
	void preparePotential(float[] a, int nx, int ny, int nz) {
		// Work backwards so the expanded rows never overwrite unread values.
		// Layout: last XYZ, original row, first two XYZs. Four spare floats
		// at the end of the volume keep the last 16-lane load in bounds.
		int width = 3*nx;
		for(int row=ny*nz-1; row>=0; row--) {
			int start = row*(width+9);
			System.arraycopy(a, row*width, a, start+3, width);
			System.arraycopy(a, start+width, a, start, 3);
			System.arraycopy(a, start+3, a, start+width+3, 6);
		}
	}

	// Each vector carries four adjacent XYZ tuples. Only lanes 0..11 contribute.
	private static final VectorShuffle<Float> YZX = VectorShuffle.fromOp(S, i -> i < 12 ? i/3*3+(i+1)%3 : i);
	private static final VectorShuffle<Float> ZXY = VectorShuffle.fromOp(S, i -> i < 12 ? i/3*3+(i+2)%3 : i);
	private static final VectorShuffle<Float> NEXT = VectorShuffle.fromOp(S, i -> (i+3)&15);
	private static final VectorShuffle<Float> PAIR = VectorShuffle.fromOp(S, i -> (i+6)&15);
	private static final VectorMask<Float> Y = VectorMask.fromLong(S, 0x492);
	private static final VectorMask<Float> Z = VectorMask.fromLong(S, 0x924);

	private static FloatVector coefficients(float a, float b, float c, float d) {
		return FloatVector.fromArray(S, new float[]{a,a,a,b,b,b,c,c,c,d,d,d,0,0,0,0}, 0);
	}

	// Catmull-Rom weights and their derivatives in Horner form.
	private static final FloatVector A = coefficients(-.5f, 1.5f, -1.5f, .5f);
	private static final FloatVector B = coefficients(1, -2.5f, 2, -.5f);
	private static final FloatVector C = coefficients(-.5f, 0, .5f, 0);
	private static final FloatVector D = coefficients(0, 1, 0, 0);
	private static final FloatVector A3 = A.mul(3), B2 = B.mul(2);

	private static FloatVector splat(float value) {
		return FloatVector.broadcast(S, value);
	}

	@Override
	PVector samplePotential(float[] a, int nx, int ny, int nz,
			float x, float y, float z, PVector out) {
		int ix = (int)x, iy = (int)y, iz = (int)z;
		float u = x-ix, v = y-iy, w = z-iz;
		int stride = 3*(nx+3);
		int y0 = stride*(iy == 0 ? ny-1 : iy-1);
		int y1 = stride*iy;
		int y2 = iy+1 == ny ? 0 : y1+stride;
		int y3 = y2+stride == stride*ny ? 0 : y2+stride;

		var a0 = splat(HCurlSampler.weight(0,v));
		var a1 = splat(HCurlSampler.weight(1,v));
		var a2 = splat(HCurlSampler.weight(2,v));
		var a3 = splat(HCurlSampler.weight(3,v));
		var d0 = splat(HCurlSampler.derivative(0,v));
		var d1 = splat(HCurlSampler.derivative(1,v));
		var d2 = splat(HCurlSampler.derivative(2,v));
		var d3 = splat(HCurlSampler.derivative(3,v));

		// Contract Y and Z first, keeping X and all three components in lanes.
		var value = FloatVector.zero(S);
		var dy = value;
		var dz = value;
		int layer = iz == 0 ? nz-1 : iz-1;
		for(int k=0; k<4; k++) {
			int i = 3*ix + stride*ny*layer;
			var l = FloatVector.fromArray(S, a, i+y0);
			var m = FloatVector.fromArray(S, a, i+y1);
			var n = FloatVector.fromArray(S, a, i+y2);
			var r = FloatVector.fromArray(S, a, i+y3);
			var row = r.fma(a3, n.fma(a2, m.fma(a1, l.mul(a0))));
			var slope = r.fma(d3, n.fma(d2, m.fma(d1, l.mul(d0))));
			var weight = splat(HCurlSampler.weight(k,w));
			value = row.fma(weight, value);
			dy = slope.fma(weight, dy);
			dz = row.fma(splat(HCurlSampler.derivative(k,w)), dz);
			if(++layer == nz) layer = 0;
		}

		var t = splat(u);
		var wx = A.fma(t,B).fma(t,C).fma(t,D);
		var dx = value.mul(A3.fma(t,B2).fma(t,C));
		dy = dy.mul(wx);
		dz = dz.mul(wx);
		// Form the curl per tuple, then add the four X contributions.
		var positive = dz.blend(dx,Y).blend(dy,Z).rearrange(ZXY);
		var negative = dy.blend(dz,Y).blend(dx,Z).rearrange(YZX);
		var sum = positive.sub(negative);
		sum = sum.add(sum.rearrange(PAIR));
		sum = sum.add(sum.rearrange(NEXT));
		return out.set(sum.lane(0), sum.lane(1), sum.lane(2));
	}
}
