#!/usr/bin/env python3
"""Build a real 2x geographic detail level, not an interpolation of old tiles.

Input: the public-domain NASA/USGS MDIM2.1 colorized 1km copy linked in README.
The original file is deliberately not stored in the repository. The digest,
raster convention and common brightness basis are fixed for reproducibility.
Requires Pillow and NumPy (build time only, no browser dependencies).
"""
from pathlib import Path
import argparse
import hashlib
import json
import math
import numpy as np
from PIL import Image, ImageFilter

SOURCE_SHA1 = '47824122f0d0ddb38743d756ad0af60673cdd5a7'
SOURCE_SIZE = (21339, 10670)
SOURCE_BYTES = 36708552
SOURCE_URL = 'https://upload.wikimedia.org/wikipedia/commons/1/1f/Mars_Viking_MDIM21_ClrMosaic_1km.jpg'
SOURCE_CATALOG = 'https://astrogeology.usgs.gov/search/map/mars_viking_colorized_global_mosaic_232m'
OUTPUT_SIZE = (12288, 6144)
TILE = 1536
MARS_RADIUS_KM = 3389.5
HALO = 4
ROOT = Path(__file__).resolve().parents[1]

def digest(path, algorithm):
    h = hashlib.new(algorithm)
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()

def build(source, destination):
    if source.stat().st_size != SOURCE_BYTES or digest(source, 'sha1') != SOURCE_SHA1:
        raise SystemExit('Incorrect source bytes/digest; refusing to generate tiles.')
    # This one known public source is intentionally larger than Pillow's
    # generic image safety threshold. Only accepted after byte/hash verification.
    Image.MAX_IMAGE_PIXELS = SOURCE_SIZE[0] * SOURCE_SIZE[1]
    with Image.open(source) as image:
        if image.size != SOURCE_SIZE or image.format != 'JPEG':
            raise SystemExit('Unexpected source dimensions/format.')
        gray = image.convert('L')
    fine = np.asarray(gray.resize(OUTPUT_SIZE, Image.Resampling.LANCZOS))
    low = np.asarray(gray.resize((1200, 600), Image.Resampling.LANCZOS).resize(
        OUTPUT_SIZE, Image.Resampling.BICUBIC))
    del gray
    destination.mkdir(parents=True, exist_ok=True)
    tiles = []
    width, height = OUTPUT_SIZE
    for row in range(height // TILE):
        for col in range(width // TILE):
            # One global downsample and one common 1200 x 600 low-pass; no
            # independent contrast stretching or per-tile geographic shift.
            # The small halo across every tile border preserves smoothing
            # continuity. Longitude wraps, latitude clamps at polar edges.
            iy = np.clip(np.arange(row * TILE - HALO, (row + 1) * TILE + HALO), 0, height - 1)
            ix = np.arange(col * TILE - HALO, (col + 1) * TILE + HALO) % width
            a = fine[np.ix_(iy, ix)].astype(np.float32)
            b = low[np.ix_(iy, ix)].astype(np.float32)
            residual = np.clip(np.rint(128 + 1.45 * (a - b)), 0, 255).astype(np.uint8)
            tile = Image.fromarray(residual).filter(ImageFilter.GaussianBlur(.35)).crop(
                (HALO, HALO, HALO + TILE, HALO + TILE))
            path = destination / f'{row}-{col}.webp'
            tile.save(path, format='WEBP', quality=50, method=5)
            tiles.append({
                'row': row, 'column': col, 'file': path.name,
                'bytes': path.stat().st_size, 'sha256': digest(path, 'sha256')
            })
            print(path.name, path.stat().st_size, flush=True)
    manifest = {
        'schema': 1,
        'id': 'mdim-12k',
        'source': {
            'name': 'NASA/USGS Viking MDIM 2.1 colorized global public 1 km copy',
            'url': SOURCE_URL,
            'catalog': SOURCE_CATALOG,
            'copyright': 'Public Domain Mark (Wikimedia Commons source file)',
            'sha1': SOURCE_SHA1,
            'bytes': SOURCE_BYTES,
            'width': SOURCE_SIZE[0], 'height': SOURCE_SIZE[1],
            'note': 'The bundled input is the public roughly 1 km copy, not the native 232 m catalog product.'
        },
        'projection': {
            'name': 'Equirectangular', 'longitude': 'east-positive; -180 to +180',
            'latitude': 'north +90 to south -90', 'origin': 'top-left; same sampling convention as assets/detail',
            'longitudeWrap': True
        },
        'raster': {
            'width': width, 'height': height, 'tileSize': TILE,
            'columns': width // TILE, 'rows': height // TILE,
            'equatorialKmPerPixel': 2 * math.pi * MARS_RADIUS_KM / width,
            'encoding': '8-bit brightness residual in RGB WebP; neutral value 128',
            'build': 'L Lanczos downsample of verified original; common 1200x600 Lanczos/Bicubic low-pass; clamp(round(128+1.45*(fine-low)),0,255); GaussianBlur(0.35) with wrap halo; WebP q50'
        },
        'totalTileBytes': sum(t['bytes'] for t in tiles), 'tiles': tiles
    }
    (destination / 'manifest.json').write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + '\n')
    print('TOTAL', manifest['totalTileBytes'], 'B; source not copied to site.')

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path, help='verified original JPEG, outside the repository')
    parser.add_argument('--destination', type=Path, default=ROOT/'assets'/'detail-fine')
    args = parser.parse_args()
    build(args.source, args.destination)
