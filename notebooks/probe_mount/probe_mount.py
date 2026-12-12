import os
for root, dirs, files in os.walk("/kaggle/input"):
    for f in files:
        print(os.path.join(root, f))
print("--- dirs ---")
for root, dirs, files in os.walk("/kaggle/input"):
    for d in dirs:
        print("DIR:", os.path.join(root, d))
