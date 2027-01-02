"""Exact provenance exception for stages never using the changed MR-extra call.

A fresh run uses identical signatures throughout and never consults this table.
A transition applies only to these exact records, whose digests include every
product and parent hash. No control, score, price or proposed ordering is here.
"""
EARLIER = 'db89224a1b59255e1bc090d0282fe10fc63398a007094966b2e533c7cec5b686'
CURRENT = '50220caf742630ce4996163801c2175a425197a33060f4b3726f7e6e344a7456'
OLD_FILES = {
    'chain.py': '1b194659a44d5a1072fb649e56b599d2be1187266b2710555df3604702c2734f',
    'bounds.py': '7c50ac303b28646482f79e835791295a321f3bac3e0b2f52b2314e7383c6bec6',
}
SEALED = {
    'wave': 'b351cefd1d2a7af640cf8701b28c97d310dc18b35b0ccd494e64d1ecde6e3eb4',
    'finite': '85d5aac8271e968e67dbab8e9778298489645b9b92d9e0ffcb821662f434331c',
    'contrast': '3698317391d2182ae74bec6087152e6a329cb506872fe342d0847343e56f1365',
    'joint-a': '56930c679e52c2f97c6774b67cba9d7a25d4cbbdd3c441359aa6748d2bb32ea0',
    'joint-b': '340bb3bbe9636746ab3c2ebb9390eb3d28dfdff6aecda491a93b3171e39f114a',
    'pool-a': '54888f7ca8ad97840ee2a33b7143b44c490656780afdb1a665ceed809b1080c9',
    'pool-b': '1341928e2fbbc60ea7ed956d696f30aea70bc3b2a67041d72e8991dc041cec9f',
    'menus': '21e0ec0cc16a0160f357e2c1897011009123e879f81429d622fb3f225d840c06',
    'finish': '9336fd066f3d7f13b2a5bc489b25b965b64e934e2dd6fb71e2bd13da0156f6c4',
    'matched-a': 'b97a68bbb3d69a554688251c3850fde9019396a8295f833ed3fda454f77e3edd',
    'matched-b': 'b6a171f352fa5521f4b41cf71c919a69fddca9bc08f99b793229eb992d2894a1',
    'pairs': '6b2243ab881dd84e8bc78db162eb87e0623ee1aa35cd0314dca04af1cebb9db8',
    'ap': '2f92634f0dd7a6535381beaaa1411fa752dbb6187be7a3ec7f3edc5e6d565ae1',
    'prices-a': '72b2950e538bb73b1204a31636f292774cf42b1655f9974fe9b4379d93a91736',
    'prices-b': '9b70b15e56869159316769e9c24bc72da47a327d715f6895a89bf08a93d5a302',
    'prices-c': '02ac54a3dfdbd8cda6b0252dc78be7bc7ca98217f7d0c56adfc9504d76c7acc0',
    'prices': 'f982addd6a2fdbf48c7325de377a3c88b74487f814fc1c4305da154d553e5643',
    'mr-a': '94ecc78ce23026dcdfcfd11171e5b5d2f39f5b83a8eeba849ae42cccbf897d8d',
    'mr-b': '12654f7656310121a8cccfa19f002b159a78297908cc14ba4f6b7c07ca8ec754',
}


def unchanged_stage(earlier, current, stage, seal):
    if (earlier, current) != (EARLIER, CURRENT) or SEALED.get(stage) != seal:
        return False
    # Check that every solver, physical model and unrelated entry point is the
    # same. Only the configuration lookup and this record check were repaired.
    from chain import R, code, identify
    fresh = code()
    if identify(fresh) != CURRENT:
        return False
    for name, previous in OLD_FILES.items():
        fresh[R+'/'+name] = previous
    return identify(fresh) == EARLIER
