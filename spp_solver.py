import numpy as np

# Constants
C = 299792458.0 # speed of light in m/s
OMEGA_E_DOT = 7.2921151467e-5 # Earth rotation rate in rad/s

def earth_rotation_correction(sat_pos, travel_time):
    """ Correct satellite position for Earth rotation during signal travel time """
    theta = OMEGA_E_DOT * travel_time
    rot_matrix = np.array([
        [np.cos(theta),  np.sin(theta), 0],
        [-np.sin(theta), np.cos(theta), 0],
        [0,              0,             1]
    ])
    return rot_matrix @ sat_pos

def ecef_to_lla(x, y, z):
    """ Convert ECEF coordinates (X, Y, Z) to Geodetic (Lat, Lon, Alt) """
    a = 6378137.0
    f = 1.0 / 298.257223563
    e2 = 2*f - f**2
    
    lon = np.arctan2(y, x)
    p = np.sqrt(x**2 + y**2)
    lat = np.arctan2(z, p * (1 - e2))
    
    # Iterate to find exact latitude
    for _ in range(5):
        N = a / np.sqrt(1 - e2 * np.sin(lat)**2)
        h = p / np.cos(lat) - N
        lat = np.arctan2(z, p * (1 - e2 * (N / (N + h))))
        
    return np.degrees(lat), np.degrees(lon), h

def compute_position(pseudoranges, sat_positions, sat_clocks):
    """
    Computes receiver position and clock bias using Least Squares.
    pseudoranges: List/Array of N floats
    sat_positions: List/Array of Nx3 floats
    sat_clocks: List/Array of N floats
    Returns: [X, Y, Z] (ECEF), clock_bias (seconds)
    """
    pseudoranges = np.array(pseudoranges)
    sat_positions = np.array(sat_positions)
    sat_clocks = np.array(sat_clocks)
    
    n_sats = len(pseudoranges)
    if n_sats < 4:
        return None, None
        
    # Initial guess: Center of Earth
    x_est = np.zeros(4) # [X, Y, Z, c*dt]
    
    for iteration in range(10):
        H = np.zeros((n_sats, 4))
        delta_p = np.zeros(n_sats)
        
        for i in range(n_sats):
            # Calculate geometric range based on current estimate
            dx = sat_positions[i, 0] - x_est[0]
            dy = sat_positions[i, 1] - x_est[1]
            dz = sat_positions[i, 2] - x_est[2]
            r = np.sqrt(dx**2 + dy**2 + dz**2)
            
            # Earth rotation correction
            travel_time = r / C
            corrected_pos = earth_rotation_correction(sat_positions[i], travel_time)
            
            # Recalculate dx, dy, dz, r with corrected position
            dx = corrected_pos[0] - x_est[0]
            dy = corrected_pos[1] - x_est[1]
            dz = corrected_pos[2] - x_est[2]
            r = np.sqrt(dx**2 + dy**2 + dz**2)
            
            # Expected pseudorange
            p_calc = r + x_est[3] - C * sat_clocks[i]
            
            # Measurement residual
            delta_p[i] = pseudoranges[i] - p_calc
            
            # Design matrix H
            H[i, 0] = -dx / r
            H[i, 1] = -dy / r
            H[i, 2] = -dz / r
            H[i, 3] = 1.0
            
        # Solve Least Squares: dx = (H^T H)^-1 H^T dp
        try:
            dx_est = np.linalg.inv(H.T @ H) @ H.T @ delta_p
        except np.linalg.LinAlgError:
            return None, None
            
        x_est += dx_est
        
        # Check convergence
        if np.linalg.norm(dx_est[0:3]) < 1e-4:
            break
            
    return x_est[0:3], x_est[3] / C
