import os
import numpy as np
from rinex_parser import RinexObsParser
from ephemeris_manager import EphemerisManager
from spp_solver import compute_position, ecef_to_lla
from exporter import export_csv, export_kml

def main():
    obs_file = "gnss_log_2026_03_21_17_17_57.26o"
    csv_file = "gnss_path.csv"
    kml_file = "gnss_path.kml"
    
    print("Parsing RINEX Observation File...")
    parser = RinexObsParser(obs_file)
    epochs = parser.parse()
    print(f"Parsed {len(epochs)} epochs.")
    
    print("Initializing Ephemeris Manager...")
    eph_mgr = EphemerisManager()
    
    results = []
    
    prev_pos = None
    prev_time = None
    
    for ep in epochs:
        time_utc = ep['time']
        sats = ep['sats']
        
        pseudoranges = []
        sat_positions = []
        sat_clocks = []
        
        for sat_id, obs in sats.items():
            pr = None
            if 'C1C' in obs:
                pr = obs['C1C']
            elif 'C2I' in obs:
                pr = obs['C2I']
                
            if pr is None or pr == 0.0:
                continue
                
            # Get Satellite Position
            pos, clk = eph_mgr.get_sat_pos(sat_id, time_utc)
            if pos is not None and clk is not None:
                pseudoranges.append(pr)
                sat_positions.append(pos)
                sat_clocks.append(clk)
                
        if len(pseudoranges) >= 4:
            rec_pos, dt = compute_position(pseudoranges, sat_positions, sat_clocks)
            if rec_pos is not None:
                lat, lon, alt = ecef_to_lla(rec_pos[0], rec_pos[1], rec_pos[2])
                
                vx, vy, vz = 0.0, 0.0, 0.0
                if prev_pos is not None and prev_time is not None:
                    dt_sec = (time_utc - prev_time).total_seconds()
                    if dt_sec > 0 and dt_sec < 5.0: # avoid huge jumps if gap
                        vx = (rec_pos[0] - prev_pos[0]) / dt_sec
                        vy = (rec_pos[1] - prev_pos[1]) / dt_sec
                        vz = (rec_pos[2] - prev_pos[2]) / dt_sec
                        
                prev_pos = rec_pos
                prev_time = time_utc
                
                results.append({
                    'time': time_utc.isoformat(),
                    'lat': lat,
                    'lon': lon,
                    'alt': alt,
                    'vx': vx,
                    'vy': vy,
                    'vz': vz
                })
                
    print(f"Computed {len(results)} positions out of {len(epochs)} epochs.")
    
    export_csv(results, csv_file)
    export_kml(results, kml_file)
    print("Done!")

if __name__ == "__main__":
    main()
