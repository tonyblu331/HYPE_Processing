package hype.extended.utility;

import processing.core.PVector;

/**
 * A volume of vectors on a unit grid. Integer coordinates are sample
 * locations. Sample between them with trilinear interpolation.
 */
public class HFlowField3D {
	private final int nx, ny, nz, plane, components;
	private final float[] data;

	public HFlowField3D(int columns, int rows, int layers) {
		this(columns, rows, layers, 0);
	}

	// Optional samplers can reserve space for periodic neighbors in the same buffers.
	HFlowField3D(int columns, int rows, int layers, int padding) {
		if(columns < 1 || rows < 1 || layers < 1)
			throw new IllegalArgumentException("Each dimension must be positive");
		nx = columns;
		ny = rows;
		nz = layers;
		plane = Math.multiplyExact(nx, ny);
		components = Math.multiplyExact(Math.multiplyExact(plane, nz), 3);
		data = new float[Math.addExact(components, padding)];
	}

	public HFlowField3D set(int x, int y, int z, float vx, float vy, float vz) {
		if(analytic)
			throw new IllegalStateException("Cannot set individual velocities in a potential field");
		if(x < 0 || x >= nx || y < 0 || y >= ny || z < 0 || z >= nz)
			throw new IndexOutOfBoundsException();
		int i = 3 * (x + nx*y + plane*z);
		data[i] = vx;
		data[i+1] = vy;
		data[i+2] = vz;
		return this;
	}

	private boolean wrapping, analytic;

	/** Repeat the volume across all axes. The periods are the three grid dimensions. */
	public HFlowField3D wrap(boolean enabled) {
		if(analytic && !enabled)
			throw new IllegalStateException("Analytic curl requires a periodic volume");
		wrapping = enabled;
		return this;
	}

	private static float periodic(float x, int size) {
		if(x >= 0 && x < size) return x;
		x %= size;
		if(x < 0) x += size;
		return x == size ? 0 : x;
	}

	public PVector wrapPosition(PVector p) {
		return p.set(periodic(p.x, nx), periodic(p.y, ny), periodic(p.z, nz));
	}

	private float coordinate(float value, int size) {
		return wrapping ? periodic(value, size) : Math.max(0, Math.min(size-1, value));
	}

	/** Fill the supplied vector. Coordinates clamp to the edges unless wrapping is enabled. */
	public PVector getVector(float x, float y, float z, PVector target) {
		x = coordinate(x, nx);
		y = coordinate(y, ny);
		z = coordinate(z, nz);
		if(analytic) return samplePotential(data, nx, ny, nz, x, y, z, target);
		int ix = (int)x, iy = (int)y, iz = (int)z;
		int i = 3 * (ix + nx*iy + plane*iz);
		int dx = ix+1 < nx ? 3 : (wrapping ? -3*ix : 0);
		int dy = iy+1 < ny ? 3*nx : (wrapping ? -3*nx*iy : 0);
		int dz = iz+1 < nz ? 3*plane : (wrapping ? -3*plane*iz : 0);
		float u = x-ix, v = y-iy, w = z-iz;
		return target.set(channel(i,dx,dy,dz,u,v,w),
			channel(i+1,dx,dy,dz,u,v,w), channel(i+2,dx,dy,dz,u,v,w));
	}

	private float channel(int i, int dx, int dy, int dz, float u, float v, float w) {
		float a = mix(data[i], data[i+dx], u);
		float b = mix(data[i+dy], data[i+dy+dx], u);
		i += dz;
		float c = mix(data[i], data[i+dx], u);
		float d = mix(data[i+dy], data[i+dy+dx], u);
		return mix(mix(a,b,v), mix(c,d,v), w);
	}

	private static float mix(float a, float b, float t) {
		return a + (b-a)*t;
	}

	PVector samplePotential(float[] potential, int cols, int rows, int layers,
			float x, float y, float z, PVector target) {
		return HCurlSampler.sample(potential, cols, rows, layers, x, y, z, target);
	}

	// Called once for each normalized potential, before any animation frames.
	void preparePotential(float[] potential, int cols, int rows, int layers) {}

	private float[] curlA, curlB;

	/**
	 * Prepare two independent periodic curls. Smoothing passes set the spatial scale.
	 * Call once at setup, then call curlFrame for each frame of the loop.
	 */
	public HFlowField3D curlNoise(long seed, int passes) {
		return prepareCurl(seed, passes, false);
	}

	/**
	 * Interpolate a periodic potential and take its curl analytically.
	 * At lattice points this matches curlNoise up to rounding. Between
	 * them the interpolant has zero divergence inside each cell. Use
	 * curlNoise to return to editable, trilinear velocities.
	 */
	public HFlowField3D analyticCurlNoise(long seed, int passes) {
		return prepareCurl(seed, passes, true);
	}

	private HFlowField3D prepareCurl(long seed, int passes, boolean analytic) {
		if(passes < 0) throw new IllegalArgumentException("Negative smoothing pass count");
		this.analytic = analytic;
		java.util.Random random = new java.util.Random(seed);
		if(curlA == null) {
			curlA = new float[data.length];
			curlB = new float[data.length];
		}
		// During setup the output buffer doubles as the vector potential.
		buildCurl(random, passes, curlA);
		buildCurl(random, passes, curlB);
		if(analytic) {
			preparePotential(curlA, nx, ny, nz);
			preparePotential(curlB, nx, ny, nz);
		}
		wrapping = true;
		return curlFrame(0, 1, 1);
	}

	private void buildCurl(java.util.Random random, int passes, float[] result) {
		for(int i=0; i<components; i++) data[i] = random.nextFloat()*2-1;
		float[] src = data, dst = result;
		for(int pass=0; pass<passes; pass++) {
			stencil(src, dst, false);
			float[] tmp = src;
			src = dst;
			dst = tmp;
		}
		if(src != data) System.arraycopy(src, 0, data, 0, components);
		double energy = stencil(data, result, true);
		if(energy > 0) {
			float scale = (float)Math.sqrt((components/3)/energy);
			// The stencil uses differences two grid units apart. Catmull-Rom
			// derivatives at the knots divide those differences by two.
			if(analytic) {
				for(int i=0; i<components; i++) result[i] = data[i]*(2*scale);
			} else {
				for(int i=0; i<components; i++) result[i] *= scale;
			}
		}
	}

	// Use the same periodic neighbors for diffusion and the final centered curl.
	private double stencil(float[] src, float[] dst, boolean curl) {
		double energy = 0;
		for(int i=0; i<components; i+=3) {
			int x = i/3 % nx, y = i/3/nx % ny, z = i/3/plane;
			int l = i + (x == 0 ? nx-1 : -1)*3;
			int r = i + (x == nx-1 ? 1-nx : 1)*3;
			int b = i + (y == 0 ? ny-1 : -1)*3*nx;
			int t = i + (y == ny-1 ? 1-ny : 1)*3*nx;
			int back = i + (z == 0 ? nz-1 : -1)*3*plane;
			int front = i + (z == nz-1 ? 1-nz : 1)*3*plane;
			if(!curl) {
				for(int c=0; c<3; c++)
					dst[i+c] = (2*src[i+c]+src[l+c]+src[r+c]+src[b+c]+src[t+c]
						+src[back+c]+src[front+c])*0.125f;
				continue;
			}
			float vx = (src[t+2]-src[b+2]) - (src[front+1]-src[back+1]);
			float vy = (src[front]-src[back]) - (src[r+2]-src[l+2]);
			float vz = (src[r+1]-src[l+1]) - (src[t]-src[b]);
			dst[i] = vx;
			dst[i+1] = vy;
			dst[i+2] = vz;
			energy += vx*vx + vy*vy + vz*vz;
		}
		return energy;
	}

	/** Rotate between two curls. The field repeats exactly every period frames. */
	public HFlowField3D curlFrame(int frame, int period, float strength) {
		if(period <= 0) throw new IllegalArgumentException("Period must be positive");
		if(curlA == null) throw new IllegalStateException("Call curlNoise first");
		double angle = 2*Math.PI*Math.floorMod(frame, period)/period;
		float a = strength*(float)Math.cos(angle);
		float b = strength*(float)Math.sin(angle);
		int count = analytic ? data.length : components;
		for(int i=0; i<count; i++) data[i] = curlA[i]*a + curlB[i]*b;
		return this;
	}
}
