To link iqtree to your path you have to choose between a user-based path and a machine-based path.

A local-based path could be something like ~/bin; a machine-based path could be something like /usr/local/bin.

Go there and link to the iqtree binary. 

So I did something like:

```
cd ~/bin
ln -s /Downloads/something/bin/iqtree2 iqtree
```

ln is particularly weird about directories: I recommend not trying to do it from anywhere except the destination directory.

If you do machine-level you will need to say `sudo ln`.
