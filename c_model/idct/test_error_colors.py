#!/usr/bin/env python3
"""
Create a test image with black background and error colors
to test the LLM IDCT implementation
"""

from PIL import Image
import numpy as np

# Create a 64x64 test image
width, height = 64, 64
img = np.zeros((height, width, 3), dtype=np.uint8)

# Fill with black background
img.fill(0)

# Add error color patterns to test IDCT
# Red square in top-left
img[8:24, 8:24] = [255, 0, 0]  # Red

# Green square in top-right  
img[8:24, 40:56] = [0, 255, 0]  # Green

# Blue square in bottom-left
img[40:56, 8:24] = [0, 0, 255]  # Blue

# Yellow square in bottom-right
img[40:56, 40:56] = [255, 255, 0]  # Yellow

# White cross in center
img[28:36, 16:48] = [255, 255, 255]  # Horizontal white bar
img[16:48, 28:36] = [255, 255, 255]  # Vertical white bar

# Magenta diagonal line
for i in range(16):
    img[16+i, 16+i] = [255, 0, 255]  # Magenta
    img[16+i, 47-i] = [255, 0, 255]  # Magenta

# Cyan border
img[0, :] = [0, 255, 255]  # Top border
img[-1, :] = [0, 255, 255]  # Bottom border
img[:, 0] = [0, 255, 255]  # Left border
img[:, -1] = [0, 255, 255]  # Right border

# Save as JPEG
pil_img = Image.fromarray(img)
pil_img.save('test_error_colors.jpg', 'JPEG', quality=95)

print("Created test_error_colors.jpg with black background and error colors")
print("Image size: {}x{}".format(width, height))

