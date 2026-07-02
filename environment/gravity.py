import numpy as np
import pyshtools as pysh

class Gravity:
    def __init__(self, planet_name: str):
        self.planet_name = planet_name
        self.mu, self.radius = self.get_planet_constants(self.planet_name)
    
    def get_gravity_acceleration(self, position_vector: np.ndarray) -> np.ndarray:
        """
        Calculates the 3D acceleration vector due to standard spherical gravity.
        Formula: a = - (mu * r) / ||r||^3, where mu = GM and r the distance from the center of the planet
        
        :param position_vector: 3D NumPy array representing [x, y, z] positions in meters
        :return: 3D NumPy array representing acceleration vector [ax, ay, az] in m/s^2
        """
        distance = np.linalg.norm(position_vector)

        if distance == 0:
            raise ValueError("Position vector cannot be at the center of the coordinate system.")
        
        return - (self.mu * position_vector) / distance**3
    
    @staticmethod
    def get_planet_constants(planet_name: str):
        planet_attr = planet_name.strip().capitalize()

        try:
            planet_data = getattr(pysh.constants, planet_attr)

            mu = planet_data.gm.value
            radius = planet_data.mean_radius.value

            return mu, radius
        except AttributeError:
            raise ValueError(f"Planet '{planet_name}' data not found")
    
if __name__ == "__main__":
    try:
        # Instantiate the gravity model for Mars
        mars_gravity = Gravity("mars")
        print(f"Loaded {mars_gravity.planet_name.capitalize()} successfully!")
        print(f" -> Mu (Standard Gravitational Parameter): {mars_gravity.mu} m^3/s^2")
        print(f" -> Mean Radius: {mars_gravity.radius} meters+")
        
        # Test gravity acceleration at an arbitrary altitude above Mars' surface
        # E.g., 200km altitude on the x-axis: Mars Radius + 200,000m
        test_position = np.array([mars_gravity.radius + 200000.0, 0.0, 0.0])
        accel = mars_gravity.get_acceleration(test_position)
        print(f" -> Gravity acceleration at 200km altitude: {accel} m/s^2")
        
    except Exception as e:
        print(f"Execution failed: {e}")