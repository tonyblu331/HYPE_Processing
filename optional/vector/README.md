# Vector sampling for Java 21

This is an optional acceleration path for analytic 3D curl fields. Keep using the standard HFlowField3D in the Processing editor. This directory lives outside the normal library build because it requires the JDK incubator module at compile time and runtime.

From the repository root, point CORE at the Processing 4.5.2 core.jar and use a JDK 21 installation.

```sh
mkdir -p classes
javac -cp "$CORE" -d classes HYPE/src/main/java/hype/extended/utility/{HCurlSampler,HFlowField3D}.java
javac --add-modules jdk.incubator.vector -cp "classes:$CORE" -d classes optional/vector/*.java
java --add-modules jdk.incubator.vector -ea -cp "classes:$CORE" VectorParity
```

In a Java sketch, create the field once at setup.

```java
HFlowField3D field = HVectorFlowField3D.create(32, 32, 32).analyticCurlNoise(42, 8);
PVector velocity = new PVector();

// In draw(), update once per frame, then sample each point.
field.curlFrame(frameCount, 144, 1);
field.getVector(x, y, z, velocity);
```

The factory returns a standard scalar field when the preferred float vector is narrower than 512 bits or an axis has fewer than four cells. With no incubator module, construct HFlowField3D directly.

The accelerated path packs the final point of each row before its start and the first two points after its end. Four extra floats at the end of each buffer keep the last load within bounds. A 32 cubed field therefore uses 110,640 extra bytes across three arrays. The frame blend visits these extra samples too. This favors sketches that read many points between field updates.

The stencil still visits all 64 nodes. Changing the order of arithmetic and using fused multiply-add can change the last digits. VectorParity checks periodic samples, awkward dimensions, switching back to ordinary velocities and repeated setup. Its tolerance is an absolute velocity distance of 1e-5 at unit strength on the test data.
