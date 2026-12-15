import hype.extended.utility.HFlowField3D;
import hype.extended.utility.HVectorFlowField3D;
import processing.core.PVector;
import java.util.Random;

/** Run with assertions enabled. Also exercises the scalar fallback on narrower CPUs. */
public final class VectorParity {
	public static void main(String[] args) {
		Random random = new Random(817);
		PVector a = new PVector(), b = new PVector();
		int samples = 0;
		double squared = 0;
		float worst = 0;
		int[][] shapes = {{1,1,1}, {2,7,9}, {3,1,1}, {5,2,9}, {4,4,4}, {7,8,9}, {13,17,11}, {32,32,32}};
		for(int[] shape : shapes) {
			int nx = shape[0], ny = shape[1], nz = shape[2];
			HFlowField3D reference = new HFlowField3D(nx,ny,nz);
			HFlowField3D candidate = HVectorFlowField3D.create(nx,ny,nz);
			for(int passes : new int[]{0, 3, 8, 11}) {
				reference.analyticCurlNoise(42, passes);
				candidate.analyticCurlNoise(42, passes);
				for(int frame : new int[]{-1, 0, 47, 90, 144}) {
					reference.curlFrame(frame,144,1);
					candidate.curlFrame(frame+144,144,1);
					for(int i=0; i<10000; i++) {
						float x = i == 0 ? nx-0.01f : (random.nextFloat()*4-2)*nx;
						float y = i == 0 ? ny-0.01f : (random.nextFloat()*4-2)*ny;
						float z = i == 0 ? nz-0.01f : (random.nextFloat()*4-2)*nz;
						reference.getVector(x,y,z,a);
						assert candidate.getVector(x,y,z,b) == b;
						float error = PVector.dist(a,b);
						assert error < 1e-5f : error;
						squared += error*error;
						worst = Math.max(worst, error);
						samples++;
					}
				}
				// Switching back must expose ordinary, unpadded row storage.
				reference.curlNoise(93,passes);
				candidate.curlNoise(93,passes);
				for(int i=0; i<1000; i++) {
					float x = random.nextFloat()*nx;
					float y = random.nextFloat()*ny;
					float z = random.nextFloat()*nz;
					assert reference.getVector(x,y,z,a).equals(candidate.getVector(x,y,z,b));
				}
			}
		}
		System.out.printf("%d samples, max %.8g, RMS %.8g%n",samples,worst,Math.sqrt(squared/samples));
	}
}
