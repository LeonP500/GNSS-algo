import urllib.request
import os
import georinex as gr
import numpy as np
import datetime
import xarray as xr

# WGS84 Constants
MU = 3.986005e14
OMEGA_E_DOT = 7.2921151467e-5
F = -4.442807633e-10

class EphemerisManager:
    def __init__(self, data_dir="."):
        self.data_dir = data_dir
        self.nav_data = None

    def get_ephemeris(self, dt):
        """
        Download (if not exists) and load broadcast ephemeris for the given datetime.
        We'll use the IGN FTP server which allows anonymous downloads.
        """
        doy = dt.timetuple().tm_yday
        year = dt.year
        # IGN BRDC format: BRDC00IGS_R_YYYYDDD0000_01D_GN.rnx.gz (GN for GPS only to avoid georinex crash on NavIC)
        filename = f"BRDC00IGS_R_{year}{doy:03d}0000_01D_GN.rnx.gz"
        filepath = os.path.join(self.data_dir, filename)
        
        if not os.path.exists(filepath):
            url = f"ftp://igs.ign.fr/pub/igs/data/{year}/{doy:03d}/{filename}"
            print(f"Downloading {filename} from IGN...")
            try:
                urllib.request.urlretrieve(url, filepath)
            except Exception as e:
                # Fallback to older format if the new one isn't available
                print("Failed new format, trying older format...")
                yy = str(year)[2:]
                filename = f"brdc{doy:03d}0.{yy}n.gz"
                filepath = os.path.join(self.data_dir, filename)
                if not os.path.exists(filepath):
                    url = f"ftp://igs.ign.fr/pub/igs/data/{year}/{doy:03d}/{filename}"
                    urllib.request.urlretrieve(url, filepath)
                    
        print(f"Loading {filename} with georinex...")
        self.nav_data = gr.load(filepath)
        print("Ephemeris loaded successfully.")

    def get_sat_pos(self, sat_id, time_utc):
        """
        Compute satellite position and clock bias at time_utc.
        Returns: [X, Y, Z], sat_clock_bias
        """
        if self.nav_data is None:
            self.get_ephemeris(time_utc)
            
        sys = sat_id[0]
        # For simplicity, we implement the math for GPS (G) and Galileo (E). 
        # GLONASS (R) uses differential equations, which is much more complex.
        if sys not in ['G', 'E']:
            return None, None
            
        try:
            # Find closest ephemeris in time
            sat_ds = self.nav_data.sel(sv=sat_id)
            # drop nans along time
            sat_ds = sat_ds.dropna(dim='time', how='all')
            time_np = np.datetime64(time_utc.replace(tzinfo=None))
            
            # Find the epoch with minimum time difference
            time_diffs = np.abs(sat_ds.time.values - time_np)
            min_idx = np.argmin(time_diffs)
            eph = sat_ds.isel(time=min_idx)
            
            # Extract parameters
            # Handle possible naming variations in georinex for RINEX 3/4
            def get_val(names):
                for n in names:
                    if n in eph:
                        return float(eph[n].values)
                return 0.0

            toc = np.datetime64(eph.time.values, 's').astype(float)
            t = np.datetime64(time_np, 's').astype(float)
            
            toe = get_val(['Toe', 'TOE'])
            # Since toe is week seconds, we need to find the week.
            # But the simplest way is to compute tk = t - toc (roughly)
            # A more rigorous approach is needed for toe crossovers, but let's assume tk is small
            
            A = get_val(['sqrtA', 'SQRT A']) ** 2
            e = get_val(['e', 'Eccentricity'])
            i0 = get_val(['i0', 'Io'])
            omega = get_val(['omega', 'Omega'])
            Omega0 = get_val(['Omega0', 'Omega_0'])
            M0 = get_val(['M0'])
            delta_n = get_val(['DeltaN', 'Delta n'])
            Omega_dot = get_val(['OmegaDot', 'Omega Dot'])
            i_dot = get_val(['IDOT'])
            Cuc = get_val(['Cuc'])
            Cus = get_val(['Cus'])
            Crc = get_val(['Crc'])
            Crs = get_val(['Crs'])
            Cic = get_val(['Cic'])
            Cis = get_val(['Cis'])
            af0 = get_val(['SVclockBias', 'af0'])
            af1 = get_val(['SVclockDrift', 'af1'])
            af2 = get_val(['SVclockDriftRate', 'af2'])
            tgd = get_val(['TGD'])
            
            # Time from ephemeris epoch
            tk = t - toc
            if tk > 302400: tk -= 604800
            elif tk < -302400: tk += 604800
            
            n0 = np.sqrt(MU / A**3)
            n = n0 + delta_n
            Mk = M0 + n * tk
            
            # Solve Kepler's equation for Eccentric Anomaly Ek
            Ek = Mk
            for _ in range(10):
                Ek = Mk + e * np.sin(Ek)
                
            # True Anomaly vk
            num = np.sqrt(1 - e**2) * np.sin(Ek)
            den = np.cos(Ek) - e
            vk = np.arctan2(num, den)
            
            Phik = vk + omega
            
            # Second Harmonic Perturbations
            duk = Cus * np.sin(2*Phik) + Cuc * np.cos(2*Phik)
            drk = Crs * np.sin(2*Phik) + Crc * np.cos(2*Phik)
            dik = Cis * np.sin(2*Phik) + Cic * np.cos(2*Phik)
            
            uk = Phik + duk
            rk = A * (1 - e * np.cos(Ek)) + drk
            ik = i0 + dik + i_dot * tk
            
            xk_prime = rk * np.cos(uk)
            yk_prime = rk * np.sin(uk)
            
            Omegak = Omega0 + (Omega_dot - OMEGA_E_DOT) * tk - OMEGA_E_DOT * get_val(['Toe', 'TOE'])
            # Note: The true formula uses toe, here tk is w.r.t toc (which is usually the same as toe).
            
            Xk = xk_prime * np.cos(Omegak) - yk_prime * np.cos(ik) * np.sin(Omegak)
            Yk = xk_prime * np.sin(Omegak) + yk_prime * np.cos(ik) * np.cos(Omegak)
            Zk = yk_prime * np.sin(ik)
            
            # Clock correction
            delta_tr = F * e * np.sqrt(A) * np.sin(Ek)
            dt_sv = af0 + af1 * tk + af2 * tk**2 + delta_tr - tgd
            
            return np.array([Xk, Yk, Zk]), dt_sv
            
        except Exception as ex:
            return None, None

if __name__ == "__main__":
    em = EphemerisManager()
    dt = datetime.datetime(2026, 3, 21, 15, 18, 15, tzinfo=datetime.timezone.utc)
    em.get_ephemeris(dt)
    pos, clk = em.get_sat_pos("G02", dt)
    print("G02 Pos:", pos, "Clk:", clk)
