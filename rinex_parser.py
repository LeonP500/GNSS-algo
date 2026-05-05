import datetime

class RinexObsParser:
    def __init__(self, filepath):
        self.filepath = filepath
        self.header = {}
        self.obs_types = {}
        self.epochs = []

    def parse(self):
        with open(self.filepath, 'r') as f:
            lines = f.readlines()

        idx = 0
        # Parse Header
        while idx < len(lines):
            line = lines[idx]
            if "END OF HEADER" in line:
                idx += 1
                break
            if "SYS / # / OBS TYPES" in line:
                sys_char = line[0]
                # the observable types start from column 6 and are space-separated
                num_obs = int(line[3:6].strip())
                obs_list = line[6:60].split()
                # handle continuation lines if more than 13 observables (unlikely for this simple log, but possible)
                while len(obs_list) < num_obs:
                    idx += 1
                    line = lines[idx]
                    obs_list.extend(line[6:60].split())
                self.obs_types[sys_char] = obs_list
            idx += 1

        # Parse Data
        while idx < len(lines):
            line = lines[idx]
            if line.startswith('>'):
                # Epoch header: > YYYY MM DD HH MM SS.SSSSSSS  FLAG NUM_SATS
                parts = line[1:].strip().split()
                if len(parts) >= 8:
                    year, month, day, hour, minute = map(int, parts[0:5])
                    sec = float(parts[5])
                    flag = int(parts[6])
                    num_sats = int(parts[7])
                    
                    # Convert to datetime
                    # handle fractional seconds
                    sec_int = int(sec)
                    microsec = int((sec - sec_int) * 1e6)
                    dt = datetime.datetime(year, month, day, hour, minute, sec_int, microsec, tzinfo=datetime.timezone.utc)
                    
                    epoch_data = {
                        'time': dt,
                        'flag': flag,
                        'sats': {}
                    }
                    
                    # Read satellite data for this epoch
                    for _ in range(num_sats):
                        idx += 1
                        if idx >= len(lines): break
                        sat_line = lines[idx]
                        sat_id = sat_line[0:3]
                        sys_char = sat_id[0]
                        
                        if sys_char not in self.obs_types:
                            continue
                        
                        sys_obs_types = self.obs_types[sys_char]
                        sat_obs = {}
                        
                        # Read 16-character chunks
                        for i, obs_name in enumerate(sys_obs_types):
                            start_col = 3 + i * 16
                            end_col = start_col + 16
                            if start_col < len(sat_line):
                                val_str = sat_line[start_col:end_col].strip()
                                if val_str:
                                    try:
                                        # Data is usually F14.3, sometimes missing or with LLI/SSI appended.
                                        # We just extract the float part. The last two characters might be LLI and SSI.
                                        # Wait, in GNSSLogger, it's usually just a space-separated number, but standard RINEX has LLI/SSI.
                                        # Let's take the first 14 characters for the float value.
                                        num_str = val_str
                                        if len(val_str) > 14 and not val_str.endswith(' '):
                                            # It might have attached flags if it was exactly 16 chars wide without spaces
                                            num_str = sat_line[start_col:start_col+14].strip()
                                        
                                        sat_obs[obs_name] = float(num_str)
                                    except ValueError:
                                        pass
                        
                        epoch_data['sats'][sat_id] = sat_obs
                    
                    self.epochs.append(epoch_data)
            idx += 1
            
        return self.epochs

if __name__ == "__main__":
    parser = RinexObsParser("gnss_log_2026_03_21_17_17_57.26o")
    epochs = parser.parse()
    print(f"Parsed {len(epochs)} epochs.")
    if epochs:
        print("First epoch data:", epochs[0]['time'])
        print(f"Satellites seen in first epoch: {len(epochs[0]['sats'])}")
        # Print first sat data
        first_sat = list(epochs[0]['sats'].keys())[0]
        print(f"Data for {first_sat}: {epochs[0]['sats'][first_sat]}")
