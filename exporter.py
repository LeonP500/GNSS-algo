import csv
import simplekml

def export_csv(results, filename):
    """
    results: list of dicts with keys: time, lat, lon, alt, vx, vy, vz
    """
    if not results:
        print("No results to export.")
        return
        
    keys = ['time', 'lat', 'lon', 'alt', 'vx', 'vy', 'vz']
    
    with open(filename, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        for row in results:
            writer.writerow(row)
    print(f"Exported to {filename}")

def export_kml(results, filename):
    """
    results: list of dicts with keys: time, lat, lon, alt
    """
    if not results:
        return
        
    kml = simplekml.Kml()
    coords = [(row['lon'], row['lat'], row['alt']) for row in results]
    
    # Create a LineString
    ls = kml.newlinestring(name="GNSS Path")
    ls.coords = coords
    ls.extrude = 1
    ls.altitudemode = simplekml.AltitudeMode.relativetoground
    ls.style.linestyle.width = 3
    ls.style.linestyle.color = simplekml.Color.red
    
    # Add points
    for i, row in enumerate(results):
        if i % 10 == 0:  # Add a point every 10 epochs
            pnt = kml.newpoint(name=str(row['time']))
            pnt.coords = [(row['lon'], row['lat'], row['alt'])]
            
    kml.save(filename)
    print(f"Exported to {filename}")
