#!/usr/bin/env python3
"""
Simple PPM to JPEG converter for testing
"""

import struct
import math

def read_ppm(filename):
    """Read PPM file and return image data"""
    with open(filename, 'rb') as f:
        # Read header
        line = f.readline().decode().strip()
        if line != 'P6':
            raise ValueError("Not a P6 PPM file")
        
        # Read dimensions
        line = f.readline().decode().strip()
        while line.startswith('#'):
            line = f.readline().decode().strip()
        width, height = map(int, line.split())
        
        # Read max value
        line = f.readline().decode().strip()
        max_val = int(line)
        
        # Read image data
        data = f.read()
        
    return width, height, data

def simple_dct_8x8(block):
    """Simple 8x8 DCT implementation"""
    result = [[0 for _ in range(8)] for _ in range(8)]
    
    for u in range(8):
        for v in range(8):
            sum_val = 0
            for x in range(8):
                for y in range(8):
                    sum_val += block[y][x] * math.cos((2*x+1) * u * math.pi / 16) * math.cos((2*y+1) * v * math.pi / 16)
            
            cu = 1/math.sqrt(2) if u == 0 else 1
            cv = 1/math.sqrt(2) if v == 0 else 1
            result[u][v] = int(0.25 * cu * cv * sum_val)
    
    return result

def create_simple_jpeg(ppm_file, jpeg_file):
    """Create a simple JPEG file from PPM"""
    width, height, data = read_ppm(ppm_file)
    
    # Convert to grayscale for simplicity
    gray_data = []
    for i in range(0, len(data), 3):
        r, g, b = data[i], data[i+1], data[i+2]
        gray = int(0.299 * r + 0.587 * g + 0.114 * b)
        gray_data.append(gray)
    
    # Create a very simple JPEG structure
    with open(jpeg_file, 'wb') as f:
        # SOI marker
        f.write(b'\xff\xd8')
        
        # JFIF APP0 marker
        f.write(b'\xff\xe0\x00\x10JFIF\x00\x01\x01\x01\x00H\x00H\x00\x00')
        
        # DQT marker (quantization table)
        f.write(b'\xff\xdb\x00C\x00')
        # Standard quantization table
        qtable = [
            16, 11, 10, 16, 24, 40, 51, 61,
            12, 12, 14, 19, 26, 58, 60, 55,
            14, 13, 16, 24, 40, 57, 69, 56,
            14, 17, 22, 29, 51, 87, 80, 62,
            18, 22, 37, 56, 68, 109, 103, 77,
            24, 35, 55, 64, 81, 104, 113, 92,
            49, 64, 78, 87, 103, 121, 120, 101,
            72, 92, 95, 98, 112, 100, 103, 99
        ]
        f.write(bytes(qtable))
        
        # SOF0 marker
        f.write(b'\xff\xc0\x00\x11\x08')
        f.write(struct.pack('>HH', height, width))
        f.write(b'\x01\x11\x00\x02\x11\x01\x03\x11\x01')
        
        # DHT marker (Huffman tables)
        f.write(b'\xff\xc4\x00\x1f\x00\x00\x01\x05\x01\x01\x01\x01\x01\x01\x00\x00\x00\x00\x00\x00\x00\x00\x01\x02\x03\x04\x05\x06\x07\x08\x09\x0a\x0b')
        f.write(b'\xff\xc4\x00\xb5\x10\x00\x02\x01\x03\x03\x02\x04\x03\x05\x05\x04\x04\x00\x00\x01\x7d\x01\x02\x03\x00\x04\x11\x05\x12\x21\x31\x41\x06\x13\x51\x61\x07\x22\x71\x14\x32\x81\x91\xa1\x08\x23\x42\xb1\xc1\x15\x52\xd1\xf0\x24\x33\x62\x72\x82\x09\x0a\x16\x17\x18\x19\x1a\x25\x26\x27\x28\x29\x2a\x34\x35\x36\x37\x38\x39\x3a\x43\x44\x45\x46\x47\x48\x49\x4a\x53\x54\x55\x56\x57\x58\x59\x5a\x63\x64\x65\x66\x67\x68\x69\x6a\x73\x74\x75\x76\x77\x78\x79\x7a\x83\x84\x85\x86\x87\x88\x89\x8a\x92\x93\x94\x95\x96\x97\x98\x99\x9a\xa2\xa3\xa4\xa5\xa6\xa7\xa8\xa9\xaa\xb2\xb3\xb4\xb5\xb6\xb7\xb8\xb9\xba\xc2\xc3\xc4\xc5\xc6\xc7\xc8\xc9\xca\xd2\xd3\xd4\xd5\xd6\xd7\xd8\xd9\xda\xe1\xe2\xe3\xe4\xe5\xe6\xe7\xe8\xe9\xea\xf1\xf2\xf3\xf4\xf5\xf6\xf7\xf8\xf9\xfa')
        
        # SOS marker
        f.write(b'\xff\xda\x00\x0c\x03\x01\x00\x02\x11\x03\x11\x00\x3f\x00')
        
        # Simple scan data (just DC coefficients for now)
        for y in range(0, height, 8):
            for x in range(0, width, 8):
                # Extract 8x8 block
                block = []
                for by in range(8):
                    row = []
                    for bx in range(8):
                        if y + by < height and x + bx < width:
                            idx = (y + by) * width + (x + bx)
                            row.append(gray_data[idx] - 128)  # Center around 0
                        else:
                            row.append(0)
                    block.append(row)
                
                # Simple DCT
                dct_block = simple_dct_8x8(block)
                
                # Quantize (simplified)
                for u in range(8):
                    for v in range(8):
                        dct_block[u][v] = dct_block[u][v] // qtable[u*8 + v]
                
                # Write DC coefficient (simplified)
                dc = dct_block[0][0]
                if dc < 0:
                    dc = -dc
                    f.write(b'\x00')  # Negative
                else:
                    f.write(b'\x01')  # Positive
                
                # Write magnitude (simplified)
                if dc > 0:
                    f.write(bytes([min(dc, 255)]))
        
        # EOI marker
        f.write(b'\xff\xd9')
    
    print(f"Created simple JPEG: {jpeg_file}")

if __name__ == "__main__":
    create_simple_jpeg("test_error_colors.ppm", "test_error_colors.jpg")

