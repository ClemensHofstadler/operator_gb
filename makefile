.PHONY: install build clean

install: build
	sage -pip install --upgrade --no-build-isolation .

build: 
	sage -python setup.py build_ext --inplace

clean:
	rm -rf __pycache__
