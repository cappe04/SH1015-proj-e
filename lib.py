from astropy.io import fits
from astropy.wcs import WCS
import numpy as np


class Data:
    def __init__(self, file_path: str):
        with fits.open(file_path) as file:
            hdu = file[1]
            wcs = WCS(hdu.header)

            self.__data = np.array(hdu.data, dtype=np.float32)
            self.__spectral_axis = wcs.spectral.pixel_to_world_values(np.arange(self.__data.shape[0])) * 1e6 # micrometer

            x_pixel_scale_deg = wcs.proj_plane_pixel_scales()[0].value
            y_pixel_scale_deg = wcs.proj_plane_pixel_scales()[1].value
            pixel_scale_deg = (x_pixel_scale_deg + y_pixel_scale_deg) / 2

            self.pixel_len_ly = pixel_scale_deg * np.pi/180 * 168000
            self.pixel_len_km = self.pixel_len_ly * 9460730472580

    @property
    def data(self):
        """  """
        return self.__data

    @property
    def spectral_axis(self):
        """"  """
        return self.__spectral_axis

    def get_image(self, layer: int):
        return self.__data[layer-1, :, :]

    def get_spectrum(self, x: int, y: int):
        return self.__data[:, y-1, x-1]


class Background:
    # def __init__(self, data: Data, *, points: list[tuple[int, int]]):
    def __init__(self, data: Data, pixel):
        # self.__points = points
        self.__pixel = pixel
        self.__data = data

        self.slope: float | None = None
        self.intercept: float | None = None

    def __call__(self, x):
        if self.slope is None or self.intercept is None:
            raise Exception("Must fit background before evaluating")

        return self.slope * x + self.intercept


    def fit(self, clip: int | None = None, s: slice | None= None) -> bool:
        spec = self.__data.get_spectrum(*self.__pixel)

        s = s or slice(0, len(spec))

        if not clip is None:
            spec = np.where(spec < clip, spec, np.nan)

        idx = np.isfinite(self.__data.spectral_axis[s]) & np.isfinite(spec[s])
        
        if len(self.__data.spectral_axis[s][idx]) == 0 or len(spec[s][idx]) == 0:
            return False
        
        self.slope, self.intercept = np.polyfit(self.__data.spectral_axis[s][idx], spec[s][idx], 1)
        return True

    # def fit(self, clip: int | None = 10, s: slice | None= None) -> None:
    #     specs = np.array(list(
    #         map(self.__data.get_spectrum, *zip(*self.__points))
    #     ))

    #     if clip is None:
    #         # raise NotImplementedError("clip = None is not implemented yet")
    #         mean_specs = np.nanmean(
    #             specs, axis=0
    #         )
    #     else:
    #         mean_specs = np.nanmean(
    #             np.where(specs < clip, specs, np.nan), axis=0
    #         )

    #     if s is None:

    #         idx = np.isfinite(self.__data.spectral_axis) & np.isfinite(mean_specs)

    #         self.slope, self.intercept = np.polyfit(self.__data.spectral_axis[idx], mean_specs[idx], 1)

    #     else:
    #         idx = np.isfinite(self.__data.spectral_axis[s]) & np.isfinite(mean_specs[s])

    #         self.slope, self.intercept = np.polyfit(self.__data.spectral_axis[s][idx], mean_specs[s][idx], 1)

class Ellipse:
    def __init__(self, a: float, b: float, cx: float, cy: float, angle: float):
        self.a = a
        self.b = b
        self.cx = cx
        self.cy = cy
        self.angle = angle

    def __call__(self, t_: float) -> tuple[float, float]:
        t = t_*np.pi*2
        theta = self.angle / 180 * np.pi
        xp = self.a*np.cos(t)/2
        yp = self.b*np.sin(t)/2
        x = self.cx + xp*np.cos(theta) - yp*np.sin(theta)
        y = self.cy + xp*np.sin(theta) + yp*np.cos(theta)
        return x, y

    def get_pixels(self):
        t = np.linspace(0, 1, 1000)
        points = np.array(np.vectorize(self)(t))
        points = np.round(points).astype(np.uint)
        points = np.unique(points, axis=1, sorted=False)
        return points

    def get_mask(self, shape):
        t = np.linspace(0, 1, 1000)
        # points = np.array(np.vectorize(self)(t))
        # points = np.round(points).astype(np.uint)
        # points = np.unique(points, axis=1, sorted=False)
        points = self.get_pixels()
        mask = np.zeros(shape, dtype=bool)
        # mask[tuple(points)] = True
        mask[points[1, :], points[0, :]] = True
        return mask

    @classmethod
    def from_file(cls, path: str):
        with open(path, "r") as file:
            ellipse = cls(*map(float, file.read().split(";")))
        return ellipse


def closest_index(array, value):
    return np.abs(array - value).argmin()

def closest_slice(array, value1, value2):
    return slice(closest_index(array, value1), closest_index(array, value2)+1)

def fit_normal(spectral_axis, spec, background: Background):
    """Fits a normal curve to a spectrum. The spectrum should be sliced to only contain one peak."""
    X = spectral_axis
    Y = spec

    correct_Y = np.clip(Y - background(X), 0, None)

    if not np.isfinite(correct_Y).all() or correct_Y.sum() == 0:
        return np.nan, np.nan, np.nan, lambda: None

    mu = np.average(X, weights=correct_Y)
    std = np.sqrt(np.average((X - mu)**2, weights=correct_Y))
    a = correct_Y.max()

    def fn(x):
        return a * np.exp(-(x - mu)**2 / (2 * std**2)) + background(x)

    return mu, std, a, fn

def speed_from_doppler(wl_ref, wl_measured, mps = True):
    """Returns the speed of a pixel based on the shift of wavelength. Stadard v [m/s], option v/c.
    Rounds to lowest sig fig"""
    if not np.isfinite(wl_measured):
        return np.nan
    
    # if wl_measured == np.nan:
    #     return np.nan

    c = 299792458
    sigfig = min(len(str(wl_ref))-1, len(str(wl_measured))-1)
    v = c*(wl_measured**2 - wl_ref**2) / (wl_ref**2 + wl_measured**2)
    integers = len(str(round(v)))
    if mps == True: 
        return round(v, sigfig - integers) 
    else: 
        n = 0
        while int(v/c) == 0:
            v = v * 10
            n += 1
        return round(v/c / 10**n , n + sigfig)


def get_velocity_map(data: Data, spectral_range, rest_wavelength, clip=None, s=None):
    s = closest_slice(data.spectral_axis, *spectral_range)

    @np.vectorize
    def fit_velocity(row, col):
        spec = data.get_spectrum(col+1, row+1)[s]

        background = Background(data, (col+1, row+1))
        if not background.fit(s=s, clip=clip):
            return np.nan

        mu, *_ = fit_normal(data.spectral_axis[s], spec, background)
        vel = speed_from_doppler(rest_wavelength, mu)
        return vel

    rows, cols = np.indices(data.data[0, :, :].shape)
    return fit_velocity(rows, cols)

def radial_velocity_angle(x, y, vel, ellipse: Ellipse):
    """returns the radial velocity and angle of pixel from vertical"""
    alpha = (90-ellipse.angle)*(np.pi/180)
    a = ellipse.a
    b = ellipse.b
    cx = ellipse.cx
    cy = ellipse.cy

    bx = np.cos(alpha)*(x-cx) - np.sin(alpha)*(y-cy)
    by = np.sin(alpha)*(x-cx) + np.cos(alpha)*(y-cy)

    phi = np.arccos(a/b)

    if by > 0:
        theta = np.arctan((a*bx)/(b*by))
    elif by == 0:
        if bx > 0:
            theta = np.pi/2
        else:
            theta = -np.pi/2
    elif bx >= 0:
        theta = np.arctan((a*bx)/(b*by)) + np.pi
    else:
        theta = np.arctan((a*bx)/(b*by)) - np.pi

    return vel/(np.cos(theta)*np.sin(phi)), theta + alpha

if __name__ == "__main__":
    data = Data("data/fits/jw03131-o001_t001_nirspec_g140h-f100lp_s3d.fits")
    ellipse = Ellipse.from_file("data/ellipse.txt")
    mask = ellipse.get_mask(data.data[0, :, :].shape)
