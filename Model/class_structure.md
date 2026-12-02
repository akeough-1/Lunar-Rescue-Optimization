# Class Structure

## Key

### Independent class
**S** static attribute

**I** input attribute

**->** derived attribute

**f** function

**sf** static function

## Structure

### Space Object (big gravity object)
**S** gravitational constant - const float

**I** mass (kg) - float

**I** radius (km) - float

**I** atmosphere altitude above surface (km) - optional float

**->** radius (m) - float
    
**->** gravitational parameter mu - float

**->** sphere of influence (m) - float

**->** orbit altitude bounds (m) - list\[ float \]

### Orbit
**S** number of points - const int

**S** random position (theta) bounds (deg) - tuple( 0.0 360.0 )

**S** random argument of periapsis bounds (deg) - tuple( 0.0 360.0 )

**S** random inclination bounds (deg) - tuple( 0.0 90.0 )

**S** random RAAN bounds (deg) - tuple( 0.0 360.0 )

**I** orbit body - Space Object

**I** Keplarian Parameters - optional dict (random if None)

**->** Cartesian coordinates - np.ndarry\[ num points x 3 \]

**f** generate random orbit (self) -> Keplarian Parameters dict

**sf** Keplarian to Cartesian ( Keplarian dict ) -> Cartesian Coords

**sf** True Anomaly to Mean Anomaly ( True Anomaly ) -> Mean Anomaly (deg)

**sf** position to time ( orbit, theta1 (deg), theta2 (deg) ) -> transit time (s)

**sf** time to position ( orbit, theta1 (deg), transit time (s) ) -> theta2 (deg)

**f** plot orbit (self) -> opens MatPlotLib PyPlot

### Vehicle (small moving object)
**I** initial mass (kg) - float

**I** thrust (kN) - float

**->** thrust (N) - float

**I** initial fuel (kg) - float

**->** remaining fuel (kg) - float

**->** mass (kg) - float

**I** orbit - orbit

**->** cartesian location - np.ndarray\[ 1 x 3 \]

**f** burn ( magnitude (m/s) - float, direction - tuple( x,y,z ) ) -> (updates time and location)

### System (contains all objects)
**I** interceptor - Vehicle

**I** target - Vehicle

**->** time elapsed (s, starts at 0) - int