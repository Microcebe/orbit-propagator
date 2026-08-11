import numpy as np
import math
import pyshtools as pysh

class Atmosphere:
    def __init__(self, planet_name: str, config_path: str = "planets.json"):
        self.planet_name = planet_name.strip().lower()
        
        #load the JSON file
        path = Path(__file__).parent / config_path
        with open(path, "r") as file:
            database = json.load(file)
            
        if self.planet_name not in database:
            raise ValueError(f"Atmospheric data for '{self.planet_name}' not found in {config_path}.")
            
        params = database[self.planet_name]
        self.rho_0 = params["rho_0"]
        self.h_0 = params["h_0"]
        self.scale_height = params["scale_height"]
    
    def get_density(self, h: float) -> float :
        """
        Calculates the atmospheric density given the altitude (h) using the barometric formula
        Formula : rho(h) = rho_0 * exp(- (h - h_0) / H), where 
        rho_0 : reference density at a specific baseline altitude (h_0)
        h_0 : baseline altitude
        H : scale height of the planet's atmosphere

        :param h: The satellite's current altitude
        """

        # If the satellite is below the surface, density is effectively at max (or crashed)
        return self.rho_0 * np.exp(-(h - self.h_0) / self.scale_height)        
        
    
    def get_atmos_acceleration(self, 
                              position_vector: np.ndarray, 
                              velocity_vector: np.ndarray, 
                              planet_radius: float,
                              mass: float, 
                              area: float, 
        
                              cd: float = 2.2) -> np.ndarray:
        # change comment
        
        """
        Calculates the 3D acceleration vector caused by atmospheric drag.
        
        :param position_vector: 3D NumPy array [x, y, z] in meters
        :param velocity_vector: 3D NumPy array [vx, vy, vz] in m/s
        :param planet_radius: Radius of the planet in meters
        :param mass: Mass of the satellite in kg
        :param area: Cross-sectional area of the satellite in m^2
        :param cd: Drag coefficient (CubeSats are typically ~2.2)
        :return: 3D NumPy array [ax, ay, az] in m/s^2
        """

        h = np.linalg.norm(position_vector) - planet_radius

        if h > 10e6 :
            return np.ndarray([0.0, 0.0, 0.0])
        
        rho = self.get_density(h)
        v_norm = np.linalg.norm(velocity_vector)

        if v_norm == 0 :
            return np.ndarray([0.0, 0.0, 0.0])

        return - (rho * v_norm * cd * area * velocity_vector) / 2 * mass